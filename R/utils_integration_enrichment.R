# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# ============================================================================
# utils_integration_enrichment.R
# ============================================================================
# KIT-141, part 1: the enrichment kernels of the integration module. Each function takes a plain ranked table
# (identifier, value) and declared settings, and returns plain tables and lists: identifier mapping counted per omic,
# the STRING values/ranks client (httr2; the key only in the POST body, never kept), and the KEGG and Reactome
# pathway tests (seeded, no global state, no swap of method on error). No S4 object, no global variable, no file
# written. The integration module's operations, tab, record and replay call these (part 2).
# ============================================================================

# --- Constants ---

#' Fewer mapped identifiers than this is refused (KIT-141).
#' @noRd
INTEGRATION_ENRICHMENT_MIN_MAPPED <- 10L

#' The STRING release queried by default (INT-18): the stable address of version 12.5, the current release named by
#' STRING's API help (https://string-db.org/help/api/, read 2026-11-21); the version STRING reports is recorded with
#' every result.
#' @noRd
INTEGRATION_STRING_DEFAULT_HOST <- "https://version-12-5.string-db.org"

#' The refusals' sentences, by condition class. Plain words for people who are not data-science specialists; the
#' final wording is the user's (KIT-141 report). A refusal's message is its sentence, then a short detail in brackets.
#' @noRd
INTEGRATION_ENRICHMENT_REFUSALS <- c(
    integration_enrichment_parameters_invalid = "An enrichment setting is not valid.",
    # UX review G2-28: a KEGG or Reactome run before its tables were downloaded.
    integration_enrichment_parameters_invalid_no_tables = paste(
        "Press 'Download the pathway tables' first, then run the enrichment again."
    ),
    integration_enrichment_key_missing = "A STRING key is needed. Enter your own STRING key and try again.",
    integration_enrichment_too_few_mapped = paste(
        "Too few features have an identifier in the form the database uses for an enrichment test:",
        "at least 10 are needed."
    ),
    integration_enrichment_no_overlap = paste(
        "None of the features with an identifier in the right form is in a pathway of the chosen database and organism,",
        "so the pathway test cannot be run."
    ),
    integration_enrichment_service_unreachable = paste(
        "The STRING service could not be reached. Check the internet connection and try again;",
        "no result was kept."
    ),
    integration_enrichment_service_failed = paste(
        "The STRING service did not return a usable answer; no result was kept."
    ),
    integration_enrichment_service_timeout = paste(
        "The STRING service did not finish the analysis in the time allowed; no result was kept.",
        "Try again later."
    ),
    integration_enrichment_method_failed = paste(
        "The pathway test could not be run on these data; no other test was run in its place."
    ),
    # KIT-141 part 2.
    integration_enrichment_no_model = "Train a model at the Model tab before running an enrichment.",
    integration_enrichment_no_testable_set = paste(
        "No pathway has enough measured features for the test: a pathway is tested only when it holds between the",
        "smallest and the largest number of measured features set below."
    ),
    integration_enrichment_download_failed = paste(
        "The pathway tables could not be downloaded. Check the internet connection and try again; nothing was kept."
    ),
    integration_enrichment_release_changed = paste(
        "The database published a new release while its tables were being downloaded, so the tables could not be",
        "labelled with one release. Download them again."
    ),
    # KIT-352 (DRAFT wording for the owner): KEGG's reply to info/kegg has neither of the two forms the release is read from.
    integration_enrichment_release_unreadable = paste(
        "KEGG answered the question of which version its data are in with a reply that could not be read.",
        "The tables could not be labelled with a version, so none were used and nothing was kept.",
        "Report this, with today's date."
        # reportProblemText() follows it (integrationEnrichmentRefuse).
    ),
    integration_enrichment_response_mismatch = paste(
        "The saved answer of the service was for another list of features or other settings, so it was not used.",
        "Run the enrichment again."
    ),
    # KIT-183: the correlation-adjusted test (%d and %s are filled by the refusal's `values`).
    integration_enrichment_too_few_complete = paste(
        "Too few features have a value in every biological sample for the correlation-adjusted and permutation tests:",
        "at least 10 are needed. The pre-ranked test can use features with missing values."
    ),
    integration_enrichment_too_few_samples_for_test = paste(
        "The chosen test (correlation-adjusted or permutation) needs at least %d biological samples in this data set."
    ),
    integration_enrichment_test_not_offered = "This test is not offered here: %s.",
    # KIT-191 (D4 (c); VAL-115 (4): the time and the limit in seconds; %s: seconds; %d: features, biological samples,
    # terms, reorderings, the limit).
    integration_enrichment_test_too_large = paste(
        "The permutation test would take about %s seconds for this data set (%d features, %d biological samples, %d",
        "terms, %d reorderings), longer than the %d seconds allowed in the tab, where the application waits for it.",
        "Choose a correlation-adjusted test or fewer reorderings, or run it from a script."
    ),
    # KIT-184 (VAL-58 (3), VAL-62, VAL-160; ticket 8.4; proposed wording, VAL-41). The adjustment is off unless chosen
    # (VAL-160), so each of these arises only when it was switched on, and reads the same whatever the model was trained
    # on. The forms of one class, chosen by the refusal's `form`: the input saved without the factors (%s: the data
    # set, the omic, the omic); the factors not determined (%s: the data set, the reason); a data set without RUV (%s:
    # the data set, the omic).
    integration_enrichment_removed_factors_missing = paste(
        "'Adjust for removed RUV factors' was switched on, and it needs the unwanted factors that the correction removed",
        "from %s. The saved data of %s does not hold them (it was saved by an earlier version). Save the %s Summary",
        "again, import the data and train the model again. Switched off (the default), the test runs as it is."
    ),
    integration_enrichment_removed_factors_missing_undetermined = paste(
        "'Adjust for removed RUV factors' was switched on, and it needs the unwanted factors that the correction removed",
        "from %s. They could not be determined (%s), so the test cannot be run with the adjustment on this data set.",
        "Switched off (the default), the test runs as it is."
    ),
    integration_enrichment_removed_factors_missing_no_ruv = paste(
        "No correction for unwanted variation (RUV) was applied to %s in %s, so there are no removed factors to adjust",
        "for. Switch 'Adjust for removed RUV factors' off."
    ),
    # %d: the removed factors in the design, the biological samples needed, those the data set has.
    integration_enrichment_too_few_samples_for_test_covariates = paste(
        "With %d removed unwanted factor(s) in its model, the correlation-adjusted test needs at least %d biological",
        "samples in this data set; it has %d."
    ),
    # %s: the data set.
    integration_enrichment_factor_collinear = paste(
        "This factor is a combination of the unwanted factors removed from %s, so nothing is left to test once they are",
        "in the model."
    ),
    # KIT-433 (DRAFT; the owner sets the wording): the refusals of the reference organism route, the forms of one class.
    integration_enrichment_reference_route_no_mapping = paste(
        "This data set has no reference mapping, or the mapping does not name one reference organism.",
        "Run the reference mapping step first."
    ),
    integration_enrichment_reference_route_supplied = paste(
        "The reference organism you supplied cannot be used here; use one of the shipped references."
    ),
    # %s: the reference, its STRING species, the species chosen.
    integration_enrichment_reference_route_species = paste(
        "The reference mapping is to %s (STRING species %s), but species %s was chosen. Use the mapping's species."
    ),
    # %s: the reference.
    integration_enrichment_reference_route_no_string = paste(
        "STRING has no organism for the reference of this mapping (%s), so the mapping cannot be used here."
    )
)

#' KIT-433: the feature-table column that selects the reference organism route of the STRING enrichment (the column
#' KIT-167's mapping writes); the route also needs `map_status` and `reference_upid` beside it.
#' @noRd
INTEGRATION_ENRICHMENT_REFERENCE_COLUMN <- "reference_accession_used"

#' KIT-433: the columns a feature table holds when it carries a reference mapping (KIT-167; `reference_upid` KIT-433).
#' @noRd
INTEGRATION_ENRICHMENT_REFERENCE_COLUMNS <- c("reference_accession_used", "map_status", "reference_upid")

#' KIT-433: the warning floor of the reference organism route, fixed before Step 0 and not moved by it: fewer than this
#' share of an omic's ranked features resolved to exactly one STRING identifier (ambiguous count as not resolved).
#' @noRd
INTEGRATION_ENRICHMENT_REFERENCE_FLOOR <- 0.5

#' KIT-433 (VAL-1010): the duplicates rule of the reference organism route, declared in the identity of its products.
#' @noRd
INTEGRATION_ENRICHMENT_REFERENCE_DUPLICATES <- paste("highest mean over the biological samples, chosen before the test;",
    "first in the data set's order on a tie")

# --- Conditions and the key ---

#' Refuse with one of the enrichment's sentences: classed `<class>`, `integration_enrichment_refused` and
#' `integration_refused`. The message is built here from the sentence and a short detail, never from a request,
#' and any trace of the key is removed from it; no parent condition is attached (an httr2 failure carries its
#' request, and with it the key).
#' @param class The refusal's class (a name of `INTEGRATION_ENRICHMENT_REFUSALS`).
#' @param detail A short detail, or NULL.
#' @param key The key to remove from the message, or NULL.
#' @param ... Further fields of the condition (counts, the engine's message).
#' @param values KIT-183: the values a sentence with `%d` or `%s` takes, or NULL.
#' @param form KIT-184: NULL, or the form of the class's sentence (the sentence named `<class>_<form>`); the
#'   condition's class is `class` whatever the form.
#' @noRd
integrationEnrichmentRefuse <- function(class, detail = NULL, key = NULL, ..., values = NULL, form = NULL) {
    sentence <- INTEGRATION_ENRICHMENT_REFUSALS[[if (is.null(form)) class else paste(class, form, sep = "_")]]
    if (length(values)) sentence <- do.call(sprintf, c(list(sentence), values))
    # P-7: the one refusal that asks to be reported says where.
    report <- if (identical(class, "integration_enrichment_release_unreadable")) paste0(" ", reportProblemText())
    message <- if (length(detail) == 1L && !is.na(detail) && nzchar(detail)) {
        paste0(sentence, " (", detail, ")", report)
    } else {
        paste0(sentence, report)
    }
    sentence <- paste0(sentence, report)
    # UX review G2-28: the sentence on its own, for the screen.
    fields <- integrationRedactKey(list(..., sentence = sentence), key)
    stop(structure(
        class = c(class, "integration_enrichment_refused", "integration_refused", "error", "condition"),
        c(list(message = integrationRedactKey(message, key), call = NULL), fields)
    ))
}

#' Remove every occurrence of the key from a value: strings, names, list and data frame elements.
#' @param x A value.
#' @param key The key, or NULL.
#' @return `x` with the key replaced by `[removed]`.
#' @noRd
integrationRedactKey <- function(x, key) {
    if (is.null(key) || !is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key)) return(x)
    # The key as written and as encoded in an address.
    forms <- unique(c(key, utils::URLencode(key, reserved = TRUE)))
    redact <- function(text) {
        for (form in forms) text <- gsub(form, "[removed]", text, fixed = TRUE)
        text
    }
    if (is.character(x)) {
        x[] <- redact(x)
    } else if (is.list(x)) {
        x[] <- lapply(x, integrationRedactKey, key = key)
    }
    if (!is.null(names(x))) names(x) <- redact(names(x))
    x
}

#' Forget httr2's record of the last request and response. httr2 keeps both in its own environment after a call
#' (`httr2::last_request()`); the request holds the key in its body, so it must not outlive the call.
#' @noRd
integrationForgetHttpRequest <- function() {
    the <- get0("the", envir = asNamespace("httr2"), inherits = FALSE)
    if (!is.environment(the)) return(invisible(NULL))
    for (name in c("last_request", "last_response")) {
        if (exists(name, envir = the, inherits = FALSE)) assign(name, NULL, envir = the)
    }
    invisible(NULL)
}

# --- Identifier mapping ---

#' The identifier types per omic, and the rule each applies.
#' @noRd
INTEGRATION_ENRICHMENT_ID_TYPES <- list(
    proteomics = "uniprot",
    transcriptomics = "gene",
    metabolomics = c("chebi", "kegg"),
    lipidomics = c("chebi", "kegg")
)

#' One identifier from one raw value: the first token (split at `;`, `|` or `,`) that is a valid identifier of the
#' type, normalised. UniProt: an accession, isoform suffix removed. Gene: the first non-empty token, an Ensembl
#' version suffix removed. ChEBI: `CHEBI:<number>`. KEGG: a compound `C<5 digits>`, `cpd:` removed.
#' @param raw Character vector of raw values.
#' @param id_type One of `uniprot`, `gene`, `chebi`, `kegg`.
#' @return Character vector, NA where no valid identifier is found.
#' @noRd
integrationEnrichmentParseIdentifier <- function(raw, id_type) {
    uniprot <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
    one <- function(value) {
        if (is.na(value)) return(NA_character_)
        tokens <- trimws(strsplit(value, "[;|,]")[[1L]])
        tokens <- tokens[nzchar(tokens)]
        candidates <- switch(id_type,
            uniprot = sub("-[0-9]+$", "", tokens),
            gene = ifelse(grepl("^ENS[A-Z]*[0-9]+\\.[0-9]+$", tokens), sub("\\.[0-9]+$", "", tokens), tokens),
            chebi = ifelse(grepl("^(chebi:)?[0-9]+$", tokens, ignore.case = TRUE),
                paste0("CHEBI:", sub("^(chebi:)?0*([0-9])", "\\2", tokens, ignore.case = TRUE)), NA_character_),
            kegg = ifelse(grepl("^(cpd:)?C[0-9]{5}$", tokens), sub("^cpd:", "", tokens), NA_character_)
        )
        valid <- switch(id_type,
            uniprot = grepl(uniprot, candidates),
            gene = !is.na(candidates) & nzchar(candidates) & !grepl("[[:space:]]", candidates),
            !is.na(candidates)
        )
        if (any(valid)) candidates[valid][[1L]] else NA_character_
    }
    vapply(as.character(raw), one, character(1), USE.NAMES = FALSE)
}

#' Map a ranked table's features to database identifiers, by the declared rule of the omic, and count the outcome.
#'
#' Proteomics: the UniProt accession in the feature id. Transcriptomics: the gene id in the feature id. Metabolomics
#' and lipidomics: the user-chosen ChEBI or KEGG column of the feature annotation. A feature whose value is missing
#' is dropped; one without a valid identifier is unmapped; of several features with one identifier the one with the
#' largest absolute value is kept (the first in input order on a tie), the others are counted as duplicated.
#' @param ranked Data frame with `feature_id` (character) and `value` (numeric).
#' @param omic One of `proteomics`, `transcriptomics`, `metabolomics`, `lipidomics`.
#' @param id_type `uniprot` (proteomics), `gene` (transcriptomics), `chebi` or `kegg` (metabolomics, lipidomics).
#' @param annotation For metabolomics and lipidomics: a data frame with `feature_id` and the identifier column.
#' @param id_column For metabolomics and lipidomics: the identifier column of `annotation`.
#' @return `list(table, mapping, counts, rule)`: `table` the mapped features (`identifier`, `value`, `feature_id`),
#'   in input order; `mapping` every feature with its identifier and status (`mapped`, `unmapped`, `duplicated`,
#'   `missing_value`); `counts` (features, mapped, unmapped, duplicated, missing_value); `rule` the declared rule.
#'   Fewer than 10 mapped identifiers is refused (`integration_enrichment_too_few_mapped`, with the counts).
#' @noRd
integrationEnrichmentMapIdentifiers <- function(ranked, omic, id_type = INTEGRATION_ENRICHMENT_ID_TYPES[[omic]][[1L]],
    annotation = NULL, id_column = NULL) {
    invalid <- function(detail) integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", detail)
    if (!is.character(omic) || length(omic) != 1L || !omic %in% names(INTEGRATION_ENRICHMENT_ID_TYPES)) {
        invalid("the omic must be proteomics, transcriptomics, metabolomics or lipidomics")
    }
    if (!is.character(id_type) || length(id_type) != 1L || !id_type %in% INTEGRATION_ENRICHMENT_ID_TYPES[[omic]]) {
        invalid(sprintf("identifier type for %s must be one of: %s", omic,
            paste(INTEGRATION_ENRICHMENT_ID_TYPES[[omic]], collapse = ", ")))
    }
    if (!is.data.frame(ranked) || !all(c("feature_id", "value") %in% names(ranked)) || !is.numeric(ranked$value)) {
        invalid("the ranked table needs a feature_id column and a numeric value column")
    }
    feature_id <- as.character(ranked$feature_id)
    if (anyNA(feature_id) || anyDuplicated(feature_id)) invalid("feature ids must be present and unique")

    raw <- feature_id
    if (omic %in% c("metabolomics", "lipidomics")) {
        if (!is.data.frame(annotation) || !is.character(id_column) || length(id_column) != 1L ||
            !all(c("feature_id", id_column) %in% names(annotation))) {
            invalid("choose the annotation column that holds the ChEBI or KEGG identifiers")
        }
        raw <- as.character(annotation[[id_column]])[match(feature_id, as.character(annotation$feature_id))]
    }

    identifier <- integrationEnrichmentParseIdentifier(raw, id_type)
    value <- as.numeric(ranked$value)
    status <- ifelse(is.na(value), "missing_value", ifelse(is.na(identifier), "unmapped", "mapped"))
    candidate <- which(status == "mapped")
    keep_order <- candidate[order(-abs(value[candidate]), candidate)]
    status[keep_order[duplicated(identifier[keep_order])]] <- "duplicated"

    mapping <- data.frame(feature_id = feature_id, identifier = identifier, value = value, status = status,
        stringsAsFactors = FALSE)
    kept <- status == "mapped"
    table <- data.frame(identifier = identifier[kept], value = value[kept], feature_id = feature_id[kept],
        stringsAsFactors = FALSE)
    counts <- list(features = length(feature_id), mapped = sum(kept), unmapped = sum(status == "unmapped"),
        duplicated = sum(status == "duplicated"), missing_value = sum(status == "missing_value"))
    rule <- list(omic = omic, id_type = id_type, id_column = if (is.null(id_column)) NA_character_ else id_column,
        duplicates = "largest absolute value kept, first in input order on a tie",
        minimum_mapped = INTEGRATION_ENRICHMENT_MIN_MAPPED)
    if (counts$mapped < INTEGRATION_ENRICHMENT_MIN_MAPPED) {
        integrationEnrichmentRefuse("integration_enrichment_too_few_mapped",
            sprintf("%d of %d features have an identifier in the right form", counts$mapped, counts$features), counts = counts, rule = rule)
    }
    list(table = table, mapping = mapping, counts = counts, rule = rule)
}

#' Check a mapped ranked table (`identifier`, `value`): unique present identifiers, numeric values without NA.
#' @noRd
integrationEnrichmentCheckRanked <- function(ranked) {
    ok <- is.data.frame(ranked) && nrow(ranked) > 0L && all(c("identifier", "value") %in% names(ranked)) &&
        is.character(ranked$identifier) && !anyNA(ranked$identifier) && !anyDuplicated(ranked$identifier) &&
        is.numeric(ranked$value) && !anyNA(ranked$value)
    if (!ok) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the ranked table needs unique identifiers and a numeric value for each")
    }
    invisible(TRUE)
}

# --- STRING values/ranks enrichment ---

#' The STRING client's declared settings.
#' @param ge_fdr STRING's false discovery rate threshold for reported terms.
#' @param rank_direction STRING's `ge_enrichment_rank_direction`: -1, 0 or 1.
#' @param host The STRING release's stable address (its version is queried and recorded).
#' @param poll_interval_seconds Seconds between status queries.
#' @param max_polls Status queries before the job counts as not finished.
#' @param timeout_seconds Time allowed for one HTTP request.
#' @param caller_identity STRING's `caller_identity`.
#' @return A named list.
#' @noRd
integrationStringOptions <- function(ge_fdr = 0.05, rank_direction = -1L, host = INTEGRATION_STRING_DEFAULT_HOST,
    poll_interval_seconds = 10, max_polls = 90L, timeout_seconds = 60, caller_identity = "MultiScholaR") {
    list(ge_fdr = ge_fdr, rank_direction = rank_direction, host = host, poll_interval_seconds = poll_interval_seconds,
        max_polls = max_polls, timeout_seconds = timeout_seconds, caller_identity = caller_identity)
}

#' Check the STRING settings; refuse the first invalid one.
#' @noRd
integrationStringCheckOptions <- function(species, options) {
    invalid <- function(detail) integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", detail)
    number <- function(x, lower, upper) is.numeric(x) && length(x) == 1L && !is.na(x) && x >= lower && x <= upper
    if (!(is.character(species) || is.numeric(species)) || length(species) != 1L || is.na(species) ||
        !grepl("^[0-9]+$", as.character(species))) {
        invalid("the species must be a STRING species number, such as 9606")
    }
    if (!number(options$ge_fdr, 0, 1)) invalid("the STRING false discovery rate must be between 0 and 1")
    if (!number(options$rank_direction, -1, 1) || options$rank_direction != round(options$rank_direction)) {
        invalid("the STRING rank direction must be -1, 0 or 1")
    }
    if (!is.character(options$host) || length(options$host) != 1L || !grepl("^https://[^/?#]+$", options$host)) {
        invalid("the STRING address must be an https address without a path")
    }
    if (!number(options$poll_interval_seconds, 0, 600)) invalid("the waiting time must be between 0 and 600 seconds")
    if (!number(options$max_polls, 1, 1000)) invalid("the number of status queries must be between 1 and 1000")
    if (!number(options$timeout_seconds, 1, 3600)) invalid("the request time limit must be between 1 and 3600 seconds")
    if (!is.character(options$caller_identity) || length(options$caller_identity) != 1L ||
        !nzchar(options$caller_identity)) {
        invalid("the caller identity must be a short text")
    }
    invisible(TRUE)
}

#' One request to STRING: POST with the fields in a form body (or GET with no body), a user agent, a time limit and
#' retries of a busy service. Every failure is a classed refusal with no parent condition; httr2's record of the
#' request is forgotten on exit.
#' @param url The address (never carrying the key).
#' @param fields Named list of form fields, or NULL for a GET.
#' @param options `integrationStringOptions()`.
#' @param key The key, to keep it out of any message.
#' @return `list(status, body)`: the HTTP status and the body as text.
#' @noRd
integrationStringRequest <- function(url, fields, options, key) {
    on.exit(integrationForgetHttpRequest(), add = TRUE)
    request <- httr2::request(url) |>
        httr2::req_user_agent("MultiScholaR") |>
        httr2::req_timeout(options$timeout_seconds) |>
        httr2::req_retry(max_tries = 3L, backoff = \(attempt) options$poll_interval_seconds) |>
        httr2::req_error(is_error = \(response) FALSE)
    if (!is.null(fields)) request <- do.call(httr2::req_body_form, c(list(request), fields))
    response <- tryCatch(httr2::req_perform(request), error = \(e) NULL)
    rm(request)
    if (is.null(response)) {
        integrationEnrichmentRefuse("integration_enrichment_service_unreachable", key = key)
    }
    status <- httr2::resp_status(response)
    body <- tryCatch(httr2::resp_body_string(response), error = \(e) "")
    rm(response)
    if (status >= 400L) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed", sprintf("HTTP status %d", status),
            key = key)
    }
    list(status = status, body = integrationRedactKey(body, key))
}

#' Parse a STRING JSON reply to its first record (STRING answers with an array of one object).
#' @noRd
integrationStringRecord <- function(body, key, what) {
    # The reply is read before the parse's error handler is set: `body` is the request itself, passed unevaluated, and a
    # refusal raised by the request (the service unreachable) must not be taken for an unreadable reply (run-tests
    # 44783719082 and 44786840568: a refused connection was reported as "the reply could not be read").
    force(body)
    parsed <- tryCatch(jsonlite::fromJSON(body, simplifyVector = FALSE), error = \(e) NULL)
    if (is.list(parsed) && is.null(names(parsed)) && length(parsed) >= 1L) parsed <- parsed[[1L]]
    if (!is.list(parsed) || is.null(names(parsed))) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed",
            sprintf("the %s reply could not be read", what), key = key)
    }
    integrationRedactKey(parsed, key)
}

#' A field of a STRING record as one string, or NA.
#' @noRd
integrationStringField <- function(record, name) {
    value <- record[[name]]
    if (is.null(value) || length(value) != 1L || is.na(value)) NA_character_ else as.character(value)
}

#' Fetch the results table at the address STRING gave. An `api_key` in that address is taken out of it and sent in
#' the POST body instead, so the key never travels in an address.
#' @noRd
integrationStringDownload <- function(download_url, api_key, options) {
    if (is.na(download_url) || !startsWith(download_url, "https://")) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed",
            "STRING gave no https address for the results", key = api_key)
    }
    parsed <- httr2::url_parse(download_url)
    key_in_url <- "api_key" %in% names(parsed$query)
    parsed$query$api_key <- NULL
    fields <- if (key_in_url) list(api_key = api_key) else NULL
    reply <- integrationStringRequest(httr2::url_build(parsed), fields, options, api_key)
    terms <- integrationStringTermsTable(reply$body)
    if (!is.data.frame(terms)) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed", "the results table could not be read",
            key = api_key)
    }
    list(text = reply$body, terms = integrationRedactKey(terms, api_key))
}

#' KIT-429: the most identifiers one name look-up request carries. STRING's API help (https://string-db.org/help/api/,
#' read 2026-12-15) gives no number for `get_string_ids` ("some API methods will allow only a limited number of
#' proteins in each query"), so 1,000 is a cautious choice of this package; the 12,934 identifiers of an RNA view go in
#' 13 requests.
#' @noRd
INTEGRATION_STRING_LOOKUP_CHUNK <- 1000L

#' KIT-429: how many of the identifiers sent to STRING its name look-up has an entry for (`get_string_ids`, one match
#' per identifier, the input echoed). Chunked, with at most one second between requests (STRING's help asks for one
#' second between calls). A chunk that fails after the client's retries stops the look-up at once: no later chunk is
#' sent and the whole call is `unavailable`, never a partial count. The look-up never changes the submission.
#' @param identifiers The distinct identifiers sent.
#' @param species STRING species number (text).
#' @param api STRING's API address, ending in `/api/json/`.
#' @param options `integrationStringOptions()`.
#' @param api_key The key, used in the POST bodies only.
#' @param chunk The most identifiers per request.
#' @return `list(sent, recognised, unrecognised, state)`; `state` "recorded" or "unavailable" (counts NA).
#' @noRd
integrationStringLookup <- function(identifiers, species, api, options, api_key, chunk = INTEGRATION_STRING_LOOKUP_CHUNK) {
    sent <- length(identifiers)
    unavailable <- list(sent = sent, recognised = NA_integer_, unrecognised = NA_integer_, state = "unavailable")
    chunks <- split(identifiers, ceiling(seq_along(identifiers) / chunk))
    found <- character()
    for (i in seq_along(chunks)) {
        if (i > 1L) Sys.sleep(min(1, options$poll_interval_seconds))
        reply <- tryCatch(
            integrationStringRequest(paste0(api, "get_string_ids"),
                list(identifiers = paste(chunks[[i]], collapse = "\r"), species = species, limit = 1L, echo_query = 1L,
                    caller_identity = options$caller_identity, api_key = api_key), options, api_key),
            integration_enrichment_refused = \(e) NULL)
        rows <- if (!is.null(reply)) tryCatch(jsonlite::fromJSON(reply$body, simplifyVector = FALSE), error = \(e) NULL)
        if (!is.list(rows) || !is.null(names(rows))) return(unavailable)
        items <- vapply(rows, \(row) if (is.list(row) && length(row$queryItem) == 1L) as.character(row$queryItem) else NA_character_,
            character(1))
        if (anyNA(items)) return(unavailable)
        found <- c(found, items)
    }
    recognised <- length(intersect(unique(found), identifiers))
    list(sent = sent, recognised = recognised, unrecognised = sent - recognised, state = "recorded")
}

#' KIT-429: the name look-up counts of a STRING answer's request, in one form for every state: "recorded", "unavailable"
#' or "not recorded" (an answer saved before the look-up was added has no `lookup` part; its counts are NA).
#' @param request The answer's `request` part.
#' @return `list(sent, recognised, unrecognised, state)`, state "recorded", "unavailable" or "not_recorded".
#' @noRd
integrationStringLookupCounts <- function(request) {
    lookup <- request$lookup
    number <- function(x) if (is.null(x) || length(x) != 1L || is.na(x)) NA_integer_ else as.integer(x)
    state <- if (is.list(lookup) && is.character(lookup$state) && lookup$state %in% c("recorded", "unavailable")) lookup$state else
        "not_recorded"
    list(sent = number(if (state == "not_recorded") request$identifiers else lookup$sent),
        recognised = if (state == "recorded") number(lookup$recognised) else NA_integer_,
        unrecognised = if (state == "recorded") number(lookup$unrecognised) else NA_integer_, state = state)
}

#' STRING values/ranks enrichment of a mapped ranked table (KIT-141).
#'
#' Queries the release's version, submits the identifiers and values, polls the job and fetches the results table.
#' The key is used only in the POST bodies of this call: never in an address, a setting, a message or the returned
#' value, and httr2's record of the last request is cleared. Any network or service failure is a classed refusal and
#' nothing is returned.
#' @param ranked Data frame with `identifier` and `value` (`integrationEnrichmentMapIdentifiers()$table`).
#' @param api_key The user's STRING key.
#' @param species STRING species number, such as 9606.
#' @param options `integrationStringOptions()`.
#' @return `list(service, method, version, request, response, terms)`: `version` the release STRING reports
#'   (`string_version`, `string_stable_address`); `request` a summary of what was sent (no key: the settings, the
#'   number of identifiers and the SHA-256 of the identifier/value text); `response` the submission reply, the last
#'   status reply and the results table as text; `terms` the results table.
#' @noRd
integrationStringRankedEnrichment <- function(ranked, api_key, species, options = integrationStringOptions()) {
    if (!is.character(api_key) || length(api_key) != 1L || is.na(api_key) || !nzchar(trimws(api_key))) {
        integrationEnrichmentRefuse("integration_enrichment_key_missing")
    }
    requireOptionalPackage("httr2", "STRING enrichment")
    integrationEnrichmentCheckRanked(ranked)
    integrationStringCheckOptions(species, options)
    species <- as.character(species)
    api <- paste0(options$host, "/api/json/")

    # --- The release ---
    version <- integrationStringRecord(integrationStringRequest(paste0(api, "version"), NULL, options,
        api_key)$body, api_key, "version")
    version <- list(string_version = integrationStringField(version, "string_version"),
        string_stable_address = integrationStringField(version, "string_stable_address"))
    if (is.na(version$string_version)) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed", "STRING did not state its version",
            key = api_key)
    }

    # --- KIT-429: the name look-up (counts only; the submission below is unchanged) ---
    lookup <- integrationStringLookup(ranked$identifier, species, api, options, api_key)

    # --- Submission ---
    identifiers <- integrationStringIdentifiersText(ranked)
    submission <- integrationStringRecord(integrationStringRequest(paste0(api, "valuesranks_enrichment_submit"),
        list(species = species, caller_identity = options$caller_identity, identifiers = identifiers,
            api_key = api_key, ge_fdr = options$ge_fdr,
            ge_enrichment_rank_direction = as.integer(options$rank_direction)),
        options, api_key)$body, api_key, "submission")
    job_id <- integrationStringField(submission, "job_id")
    if (is.na(job_id) || identical(integrationStringField(submission, "status"), "error")) {
        integrationEnrichmentRefuse("integration_enrichment_service_failed",
            integrationStringDetail(submission, "the job was not accepted"), key = api_key)
    }

    # --- Polling ---
    status <- NULL
    polls <- 0L
    last_status <- NA_character_
    polling_started <- Sys.time()
    repeat {
        if (polls >= options$max_polls) {
            # KIT-360 (DRAFT wording): the time spent and STRING's last status are kept, so a timeout can be read.
            elapsed <- round(as.numeric(difftime(Sys.time(), polling_started, units = "secs")))
            integrationEnrichmentRefuse("integration_enrichment_service_timeout",
                sprintf("STRING was asked %d times over %d seconds and its last status was \"%s\"", polls,
                    as.integer(elapsed), if (is.na(last_status)) "none" else last_status),
                key = api_key, polls = polls, elapsed_seconds = elapsed, last_status = last_status)
        }
        Sys.sleep(options$poll_interval_seconds)
        polls <- polls + 1L
        status <- integrationStringRecord(integrationStringRequest(paste0(api, "valuesranks_enrichment_status"),
            list(api_key = api_key, job_id = job_id), options, api_key)$body, api_key, "status")
        state <- integrationStringField(status, "status")
        last_status <- state
        if (identical(state, "success")) break
        if (!is.na(state) && state %in% c("failed", "error")) {
            integrationEnrichmentRefuse("integration_enrichment_service_failed",
                integrationStringDetail(status, "the job failed"), key = api_key)
        }
    }

    # --- Results ---
    results <- integrationStringDownload(integrationStringField(status, "download_url"), api_key, options)
    request <- list(host = options$host, method = "valuesranks_enrichment", species = species,
        ge_fdr = options$ge_fdr, rank_direction = as.integer(options$rank_direction),
        caller_identity = options$caller_identity, identifiers = nrow(ranked), lookup = lookup,
        identifiers_sha256 = digest::digest(identifiers, algo = "sha256", serialize = FALSE),
        poll_interval_seconds = options$poll_interval_seconds, max_polls = options$max_polls, polls = polls,
        queried_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3%z"))
    integrationRedactKey(list(service = "STRING", method = "valuesranks_enrichment", version = version,
        request = request, response = list(submission = submission, status = status, results_tsv = results$text),
        terms = results$terms), api_key)
}

#' The identifiers and values as STRING receives them: one `identifier<TAB>value` line per feature, the values written
#' with R's `as.character()` (15 significant digits). Its SHA-256 is the request's identity.
#' @param ranked Data frame with `identifier` and `value`.
#' @noRd
integrationStringIdentifiersText <- function(ranked) {
    paste(ranked$identifier, as.character(ranked$value), sep = "\t", collapse = "\n")
}

#' STRING's results table from its text (tab-separated, with a header), or NULL when it cannot be read.
#' @noRd
integrationStringTermsTable <- function(text) {
    tryCatch(utils::read.delim(text = text, sep = "\t", quote = "", check.names = FALSE, stringsAsFactors = FALSE,
        comment.char = ""), error = \(e) NULL)
}

#' STRING's own message of a record (at most 200 characters), or `fallback` when it gives none.
#' @noRd
integrationStringDetail <- function(record, fallback) {
    detail <- integrationStringField(record, "message")
    if (is.na(detail) || !nzchar(detail)) fallback else substr(detail, 1L, 200L)
}

# --- Pathway tests (KEGG, Reactome) ---

#' The pathway test's declared settings.
#' @param p_adjust_method Multiple-testing correction, one of `stats::p.adjust.methods`.
#' @param min_size,max_size Smallest and largest pathway size tested (features of the ranked table in it).
#' @param p_cutoff Pathways with a raw p-value above this are left out of the table (1 keeps every pathway).
#' @param tie_jitter Half-width of the uniform noise added to break tied values (0: values used as they are).
#' @return A named list.
#' @noRd
integrationGseaSettings <- function(p_adjust_method = "BH", min_size = 3L, max_size = 500L, p_cutoff = 1,
    tie_jitter = 0) {
    list(p_adjust_method = p_adjust_method, min_size = min_size, max_size = max_size, p_cutoff = p_cutoff,
        tie_jitter = tie_jitter)
}

#' Check the pathway test's seed and settings; refuse the first invalid one.
#' @noRd
integrationGseaCheckSettings <- function(seed, settings) {
    invalid <- function(detail) integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", detail)
    whole <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x)
    if (!whole(seed)) invalid("the seed must be a whole number")
    if (!is.character(settings$p_adjust_method) || length(settings$p_adjust_method) != 1L ||
        !settings$p_adjust_method %in% stats::p.adjust.methods) {
        invalid("the multiple-testing correction is not known")
    }
    if (!whole(settings$min_size) || !whole(settings$max_size) || settings$min_size < 1 ||
        settings$max_size < settings$min_size) {
        invalid("the pathway sizes must be whole numbers, the smallest at least 1 and not above the largest")
    }
    if (!is.numeric(settings$p_cutoff) || length(settings$p_cutoff) != 1L || is.na(settings$p_cutoff) ||
        settings$p_cutoff <= 0 || settings$p_cutoff > 1) {
        invalid("the p-value cut-off must be above 0 and at most 1")
    }
    if (!is.numeric(settings$tie_jitter) || length(settings$tie_jitter) != 1L || is.na(settings$tie_jitter) ||
        settings$tie_jitter < 0) {
        invalid("the tie-breaking noise must be 0 or more")
    }
    invisible(TRUE)
}

#' The pathway table returned when no pathway passes: no rows, the engine's main columns.
#' @noRd
integrationEnrichmentEmptyTerms <- function() {
    data.frame(ID = character(), Description = character(), setSize = integer(), enrichmentScore = numeric(),
        NES = numeric(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), rank = numeric(),
        leading_edge = character(), core_enrichment = character(), stringsAsFactors = FALSE)
}

#' The pathway test: ranked gene-set enrichment (clusterProfiler `GSEA`) of a ranked table against pathway sets.
#'
#' Seeded: the values are sorted, tied values optionally broken with uniform noise, and the test run inside
#' `withr::with_seed(seed)` with R's default generator kinds (KIT-191 D9: Mersenne-Twister, Inversion, Rejection,
#' whatever the session's `RNGkind()`), so the caller's random state is untouched and the same input, seed and
#' settings give the same table. An error of the test is a classed refusal (`integration_enrichment_method_failed`, with the engine's
#' message in `engine_message`): no other test is run in its place.
#' @param ranked Data frame with `identifier` and `value`.
#' @param term2gene Data frame with `term` and `gene` (gene = an identifier of `ranked`).
#' @param term2name Data frame with `term` and `name` (may have no rows).
#' @param seed Whole number.
#' @param settings `integrationGseaSettings()`.
#' @return `list(method, engine, seed, settings, ranked, terms)`; `terms` the engine's table (no rows when no
#'   pathway passes the size limits and the cut-off), with raw and adjusted p-values.
#' @noRd
integrationEnrichmentGsea <- function(ranked, term2gene, term2name, seed, settings = integrationGseaSettings()) {
    requireOptionalPackage("clusterProfiler", "pathway enrichment")
    integrationEnrichmentCheckRanked(ranked)
    integrationGseaCheckSettings(seed, settings)
    if (!is.data.frame(term2gene) || !all(c("term", "gene") %in% names(term2gene)) ||
        !is.data.frame(term2name) || !all(c("term", "name") %in% names(term2name))) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the pathway tables need term and gene, and term and name, columns")
    }
    values <- stats::setNames(ranked$value, ranked$identifier)
    outcome <- withr::with_seed(seed, {
        values <- sort(values, decreasing = TRUE)
        if (settings$tie_jitter > 0) {
            values <- values + stats::runif(length(values), min = -settings$tie_jitter, max = settings$tie_jitter)
            values <- sort(values, decreasing = TRUE)
        }
        tryCatch(
            clusterProfiler::GSEA(geneList = values, TERM2GENE = term2gene[, c("term", "gene")],
                TERM2NAME = term2name[, c("term", "name")],
                minGSSize = settings$min_size, maxGSSize = settings$max_size, pvalueCutoff = settings$p_cutoff,
                pAdjustMethod = settings$p_adjust_method, verbose = FALSE),
            error = \(e) e
        )
    }, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
    if (inherits(outcome, "error")) {
        integrationEnrichmentRefuse("integration_enrichment_method_failed", conditionMessage(outcome),
            engine_message = conditionMessage(outcome))
    }
    terms <- if (is.null(outcome)) integrationEnrichmentEmptyTerms() else methods::slot(outcome, "result")
    rownames(terms) <- NULL
    engine <- list(clusterProfiler = as.character(utils::packageVersion("clusterProfiler")),
        enrichit = tryCatch(as.character(utils::packageVersion("enrichit")), error = \(e) NA_character_))
    list(method = "gsea", engine = engine, seed = seed, settings = settings,
        ranked = data.frame(identifier = ranked$identifier, value = ranked$value, stringsAsFactors = FALSE),
        terms = terms)
}

#' Check a release identifier: one non-empty string.
#' @noRd
integrationEnrichmentCheckRelease <- function(release) {
    if (!is.character(release) || length(release) != 1L || is.na(release) || !nzchar(trimws(release))) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the release of the pathway tables must be stated")
    }
    invisible(TRUE)
}

#' The pathway test over pathway sets restricted to the tested identifiers; refused when none overlaps. The entry
#' point a database's sets are passed to (KIT-183; KIT-181 calls it per Gene Ontology aspect).
#' @param ranked Data frame with `identifier` and `value` (the pre-ranked test's list).
#' @param term2gene,term2name The database's sets and names.
#' @param seed The seed of the pre-ranked and (KIT-191) permutation tests (the correlation-adjusted tests use none).
#' @param settings `integrationGseaSettings()`; the correlated tests read `min_size`, `max_size` and, for the
#'   simulation's sensitivity arm of `camera` only, `allow_neg_cor` (absent: TRUE, VAL-53 (2)); KIT-191: the permutation
#'   test reads `permutations` (absent: 1000) and `time_limit` (seconds; absent: no limit, a message instead).
#' @param test `gsea` (the pre-ranked test, unchanged), `camera` or `camera_pr` (KIT-183 5.1, 5.3); KIT-191:
#'   `camera_floor` or `permutation`.
#' @param values For the correlated tests: `integrationEnrichmentTestValues()`'s value; the sets are restricted
#'   to its identifiers (U_cam).
#' @return The test's list with `term2gene` and `term2name` as tested.
#' @noRd
integrationEnrichmentPathwayTest <- function(ranked, term2gene, term2name, seed, settings, test = "gsea", values = NULL) {
    if (identical(test, "gsea")) {
        term2gene <- unique(term2gene[term2gene$gene %in% ranked$identifier, c("term", "gene"), drop = FALSE])
        rownames(term2gene) <- NULL
        if (nrow(term2gene) == 0L) integrationEnrichmentRefuse("integration_enrichment_no_overlap")
        term2name <- unique(term2name[term2name$term %in% term2gene$term, c("term", "name"), drop = FALSE])
        rownames(term2name) <- NULL
        test <- integrationEnrichmentGsea(ranked, term2gene, term2name, seed, settings)
        return(c(test, list(term2gene = term2gene, term2name = term2name)))
    }
    if (!is.character(test) || length(test) != 1L || !test %in% INTEGRATION_ENRICHMENT_TESTS ||
        !is.list(values) || !is.matrix(values$y)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", paste("the test must be camera,",
            "camera_floor, permutation, camera_pr or gsea, and a correlated test needs the values of the data set"))
    }
    term2gene <- unique(term2gene[term2gene$gene %in% rownames(values$y), c("term", "gene"), drop = FALSE])
    rownames(term2gene) <- NULL
    if (nrow(term2gene) == 0L) integrationEnrichmentRefuse("integration_enrichment_no_overlap")
    term2name <- unique(term2name[term2name$term %in% term2gene$term, c("term", "name"), drop = FALSE])
    rownames(term2name) <- NULL
    result <- if (identical(test, "permutation")) {
        integrationEnrichmentPermutation(values, term2gene, term2name, settings, seed)
    } else {
        integrationEnrichmentCamera(values, term2gene, term2name, settings, test)
    }
    c(result, list(term2gene = term2gene, term2name = term2name))
}

#' KEGG pathway enrichment of a ranked table of KEGG compound identifiers (KIT-141).
#'
#' The caller supplies KEGG's tables and their release, so a replay can recompute offline from the returned ones.
#' @param ranked Data frame with `identifier` (KEGG compound, `C00031`) and `value`.
#' @param pathway_compounds Data frame with `pathway` (`path:<organism><5 digits>`) and `compound`
#'   (`cpd:C00031` or `C00031`).
#' @param pathway_names Data frame with `pathway` (`path:map00010`, `map00010` or the organism's id) and `name`.
#' @param organism KEGG organism code, such as `hsa`.
#' @param release KEGG release identifier of the tables.
#' @param seed Whole number.
#' @param settings `integrationGseaSettings()`.
#' @param test,values KIT-183: the test and, for a correlated test, the data set's values
#'   (`integrationEnrichmentPathwayTest()`).
#' @return The pathway test's list plus `database`, `organism`, `release`, `term2gene`, `term2name`.
#' @noRd
integrationKeggEnrichment <- function(ranked, pathway_compounds, pathway_names, organism, release, seed,
    settings = integrationGseaSettings(), test = "gsea", values = NULL) {
    integrationEnrichmentCheckRanked(ranked)
    integrationEnrichmentCheckRelease(release)
    if (!is.character(organism) || length(organism) != 1L || !grepl("^[a-z]{3,4}$", organism)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the KEGG organism must be a KEGG organism code, such as hsa")
    }
    if (!is.data.frame(pathway_compounds) || !all(c("pathway", "compound") %in% names(pathway_compounds)) ||
        !is.data.frame(pathway_names) || !all(c("pathway", "name") %in% names(pathway_names))) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the KEGG tables need pathway and compound, and pathway and name, columns")
    }
    pathway <- sub("^(path:)?", "path:", as.character(pathway_compounds$pathway))
    in_organism <- grepl(paste0("^path:", organism, "[0-9]{5}$"), pathway)
    term2gene <- data.frame(term = pathway[in_organism],
        gene = sub("^cpd:", "", as.character(pathway_compounds$compound[in_organism])), stringsAsFactors = FALSE)
    number <- function(id) regmatches(id, regexpr("[0-9]{5}$", id))
    named <- grepl("[0-9]{5}$", as.character(pathway_names$pathway))
    names_by_number <- stats::setNames(as.character(pathway_names$name[named]),
        number(as.character(pathway_names$pathway[named])))
    terms <- unique(term2gene$term)
    term2name <- data.frame(term = terms, name = unname(names_by_number[number(terms)]), stringsAsFactors = FALSE)
    term2name$name[is.na(term2name$name)] <- term2name$term[is.na(term2name$name)]
    test <- integrationEnrichmentPathwayTest(ranked, term2gene, term2name, seed, settings, test, values)
    c(list(database = "KEGG", organism = organism, release = release), test)
}

#' Reactome pathway enrichment of a ranked table of ChEBI identifiers (KIT-141).
#'
#' The organism is matched in full against the mapping's organisms, ignoring case (`resolveReactomeOrganism`, which
#' refuses an unknown or ambiguous name with class `multischolar_reactome_organism`).
#' @param ranked Data frame with `identifier` (`CHEBI:<number>`) and `value`.
#' @param chebi_to_reactome Data frame with `chebi_id`, `reactome_id`, `reactome_term`, `organism` (Reactome's
#'   ChEBI-to-pathway file).
#' @param organism Organism name, such as `Homo sapiens`.
#' @param release Reactome release identifier of the mapping.
#' @param seed Whole number.
#' @param settings `integrationGseaSettings()`.
#' @param test,values KIT-183: the test and, for a correlated test, the data set's values
#'   (`integrationEnrichmentPathwayTest()`).
#' @return The pathway test's list plus `database`, `organism`, `release`, `term2gene`, `term2name`.
#' @noRd
integrationReactomeEnrichment <- function(ranked, chebi_to_reactome, organism, release, seed,
    settings = integrationGseaSettings(), test = "gsea", values = NULL) {
    integrationEnrichmentCheckRanked(ranked)
    integrationEnrichmentCheckRelease(release)
    columns <- c("chebi_id", "reactome_id", "reactome_term", "organism")
    if (!is.data.frame(chebi_to_reactome) || !all(columns %in% names(chebi_to_reactome))) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the Reactome table needs chebi_id, reactome_id, reactome_term and organism columns")
    }
    organism <- resolveReactomeOrganism(organism, as.character(chebi_to_reactome$organism))
    rows <- chebi_to_reactome[as.character(chebi_to_reactome$organism) == organism, columns, drop = FALSE]
    chebi_number <- regmatches(as.character(rows$chebi_id), regexpr("[0-9]+", as.character(rows$chebi_id)))
    has_number <- grepl("[0-9]", as.character(rows$chebi_id))
    rows <- rows[has_number, , drop = FALSE]
    term2gene <- data.frame(term = as.character(rows$reactome_id), gene = paste0("CHEBI:", as.integer(chebi_number)),
        stringsAsFactors = FALSE)
    term2name <- data.frame(term = as.character(rows$reactome_id), name = as.character(rows$reactome_term),
        stringsAsFactors = FALSE)
    term2name <- term2name[!duplicated(term2name$term), , drop = FALSE]
    test <- integrationEnrichmentPathwayTest(ranked, term2gene, term2name, seed, settings, test, values)
    c(list(database = "Reactome", organism = organism, release = release), test)
}

# --- The legacy helpers' pathway step ---

#' The pathway step of the exported `runKeggEnrichment` and `runReactomeEnrichment`, kept as they behaved: the
#' kernel's test with their settings (seed 42, uniform tie-breaking noise of 1e-4, cut-off 0.05, `fdr`), and on an
#' error of the test their own over-representation test of the positively ranked features, as before. The kernel
#' itself never swaps the test; only these legacy functions keep their fallback.
#' @param ranked_sorted The ranked vector before the tie-breaking noise, sorted.
#' @param ranked_jittered The same vector after the legacy function's own noise (the fallback's input).
#' @param term2gene,term2name The legacy function's pathway tables.
#' @param label The legacy function's name, for its messages.
#' @return The kernel's pathway table (a data frame), the fallback's `enrichResult`, or NULL.
#' @noRd
integrationLegacyGseaStep <- function(ranked_sorted, ranked_jittered, term2gene, term2name, label) {
    test <- tryCatch(
        integrationEnrichmentGsea(
            data.frame(identifier = names(ranked_sorted), value = unname(ranked_sorted), stringsAsFactors = FALSE),
            term2gene, term2name, seed = 42L,
            settings = integrationGseaSettings(p_adjust_method = "fdr", p_cutoff = 0.05, tie_jitter = 0.0001)),
        # As before, a test that cannot run (also for want of clusterProfiler) goes to the fallback.
        integration_enrichment_method_failed = \(e) e,
        multischolar_package_missing = \(e) e
    )
    if (!inherits(test, "error")) return(test$terms)
    message(paste("GSEA error:", test$engine_message %||% conditionMessage(test)))
    message("Trying enricher instead...")
    positive_genes <- names(ranked_jittered)[ranked_jittered > 0]
    message(sprintf("   %s: Found %d positively ranked genes", label, length(positive_genes)))
    if (length(positive_genes) == 0L) return(NULL)
    tryCatch({
        enricher_result <- clusterProfiler::enricher(gene = positive_genes, universe = names(ranked_jittered),
            TERM2GENE = term2gene, TERM2NAME = term2name, pvalueCutoff = 0.05, pAdjustMethod = "fdr",
            minGSSize = 3, maxGSSize = 500)
        if (!is.null(enricher_result) && nrow(enricher_result@result) > 0) {
            message(sprintf("   %s: Enricher analysis successful with %d results", label,
                nrow(enricher_result@result)))
            enricher_result
        } else {
            message(sprintf("   %s: Enricher analysis returned no significant results", label))
            NULL
        }
    }, error = function(e2) {
        message(paste("Enricher error:", e2$message))
        NULL
    })
}

# ============================================================================
# KIT-141 part 2: enrichment of a trained model's factor (INT-18, INT-19). Two declared operations on the inputs state,
# run in the app process: the ranking of every measured feature of a data set by its correlation with the factor
# (`integration_enrichment_ranking`), and the enrichment of that ranked list (`integration_enrichment`). The STRING
# query runs between them, in the app process, with the key held only by the call; its answer and the KEGG or Reactome
# tables are saved as tables of the integration store, so the enrichment, its record and its replay need no network.
# The accepted results are kept under the model's entry on the head (references and plain values only).
# ============================================================================

INTEGRATION_ENRICHMENT_RANKING_OPERATION <- "integration_enrichment_ranking"
INTEGRATION_ENRICHMENT_OPERATION <- "integration_enrichment"
INTEGRATION_ENRICHMENT_RANKING_SCHEMA <- "multischolar.integration_enrichment_ranking.v1"
INTEGRATION_ENRICHMENT_SCHEMA <- "multischolar.integration_enrichment.v1"

#' The rule that fixes a factor's direction (INT-18): the factor is multiplied by +1 or -1 so that the weight of largest
#' absolute value over every data set of the model is positive (the first such feature in the model's data set and
#' feature order on a tie).
#' @noRd
INTEGRATION_ENRICHMENT_DIRECTION_RULE <- "largest_absolute_weight_positive"

#' The databases each omic is enriched against (INT-8).
#' @noRd
INTEGRATION_ENRICHMENT_DATABASES <- list(proteomics = "string", transcriptomics = "string",
    metabolomics = c("kegg", "reactome"), lipidomics = c("kegg", "reactome"))

#' KIT-183 (VAL-51, VAL-53): the tests of the shared kernel. `camera`: the test of record, limma's camera on each
#' feature's regression on the oriented factor, the correlation between a set's features estimated; `gsea`: the
#' pre-ranked test on each feature's correlation (KIT-141, unchanged); `camera_pr`: the labelled fallback with an assumed
#' correlation of 0.01, implemented so the simulation can measure it and offered only under outcome O2 of the ticket.
#' KIT-191 (VAL-85 (2)): `camera_floor`, camera with negative estimated correlations counted as zero
#' (`allow.neg.cor = FALSE`), and `permutation`, PCGSE's permutation of the factor's values as KIT-183's simulation
#' measured it (`integrationEnrichmentPermutation()`).
#' @noRd
INTEGRATION_ENRICHMENT_TESTS <- c("camera", "gsea", "camera_pr", "camera_floor", "permutation")

#' KIT-183: the tests offered (outcome O1 of the ticket's simulation, `docs/qa/workflow-execution/kit/kit-183/results.md`);
#' KIT-191 (VAL-85 (2)): the four tests the user chooses among, the default first.
#' @noRd
INTEGRATION_ENRICHMENT_TESTS_OFFERED <- c("camera", "camera_floor", "permutation", "gsea")

#' KIT-183: the tests that run on the data set's values (the correlated declaration) rather than on the ranked list.
#' @noRd
INTEGRATION_ENRICHMENT_CORRELATED_TESTS <- c("camera", "camera_pr", "camera_floor", "permutation")

#' KIT-184 (VAL-62; KIT-191 8.2 item 1): the tests that have a design, and so can take the unwanted factors a RUV
#' correction removed as covariates (`adjust_ruv_factors`). The pre-ranked and the permutation test have none.
#' @noRd
INTEGRATION_ENRICHMENT_DESIGN_TESTS <- c("camera", "camera_floor", "camera_pr")

#' KIT-184 (5.3 step 4): a direction of the removed factors, averaged per biological sample, is kept in the design when
#' its singular value is above this bound (absolute: the run-level factors have unit length).
#' @noRd
INTEGRATION_ENRICHMENT_COVARIATE_TOLERANCE <- 1e-8

#' KIT-184 (5.5): the smallest count of samples left after one per removed factor (n_eq) at which the test with the
#' removed factors was checked (the deciding cells of the ticket's simulation: 9 and 10); below it a result says so.
#' @noRd
INTEGRATION_ENRICHMENT_CHECKED_N_EQ <- 9L

#' KIT-183 (section 7): the canonical settings text of each correlated test, declared in its identity. KIT-191:
#' `camera_floor` is camera's text with `allow.neg.cor=FALSE`; the permutation's text holds its seed and number of
#' reorderings and is built by `integrationEnrichmentTestSettingsText()`.
#' @noRd
INTEGRATION_ENRICHMENT_TEST_SETTINGS <- c(
    camera = paste0("inter.gene.cor=NA;allow.neg.cor=TRUE;use.ranks=FALSE;trend.var=TRUE;directional=TRUE;",
        "statistic=zscoreT(moderated t, trend, approx=TRUE, method=hill);complete=all_samples;",
        "collapse=largest_mean_among_complete"),
    camera_pr = paste0("inter.gene.cor=0.01;use.ranks=FALSE;directional=TRUE;",
        "statistic=zscoreT(moderated t, trend, approx=TRUE, method=hill);complete=all_samples;",
        "collapse=largest_mean_among_complete"),
    camera_floor = paste0("inter.gene.cor=NA;allow.neg.cor=FALSE;use.ranks=FALSE;trend.var=TRUE;directional=TRUE;",
        "statistic=zscoreT(moderated t, trend, approx=TRUE, method=hill);complete=all_samples;",
        "collapse=largest_mean_among_complete"))

#' KIT-191 (ticket section 6): the permutation test's canonical settings text, with `%d` for the number of reorderings
#' and the seed. The factor's values are reordered with the model unchanged.
#' @noRd
INTEGRATION_ENRICHMENT_PERMUTATION_SETTINGS <- paste0("statistic=fisher_z(pearson);set=pcgse_t(vif=1);",
    "permute=factor_values_free;permutations=%d;p=(1+b)/(1+B);unchanged_draws=counted;ties=abs_within_1e-9;two_sided=abs;",
    "seed=%d;",
    "rng=Mersenne-Twister/Inversion/Rejection;sums=by_index;complete=all_samples;collapse=largest_mean_among_complete")

#' KIT-191 (5.2 step 5, AUDIT-KIT-193 U2): a reordering whose |t*| is below |t| by at most this much is counted as at
#' least as extreme. Exact ties occur besides the unchanged draws: a reordering that reflects the factor about its mean
#' (for example (1, 2, 3, 4) reversed) gives t* = -t for every set, and the observed t (from `stats::cor`) and t* (from a
#' matrix product) differ in their last bits, so an exact comparison would leave the count to rounding. The rounding
#' error of t is of order 1e-13 at the package's sizes, far below this tolerance, so no exact tie is lost; a draw within
#' the tolerance that is not an exact tie is counted too, which can only make p larger (the p-value stays valid).
#' @noRd
INTEGRATION_ENRICHMENT_PERMUTATION_TIE <- 1e-9

#' KIT-191 (D1, VAL-97 (1)): the numbers of reorderings offered for the permutation test, the default first.
#' @noRd
INTEGRATION_ENRICHMENT_PERMUTATIONS <- c(1000L, 10000L)

#' KIT-191 (D4 (c), VAL-97 (4)): the longest predicted run of the permutation test the Enrichment tab accepts, in
#' seconds (the tab waits for the run).
#' @noRd
INTEGRATION_ENRICHMENT_TAB_SECONDS <- 120

#' KIT-191 (5.6): the permutation test's predicted time, a * n * G * B + c * G * B + s * sum(|set|) * B seconds (n
#' biological samples, G features, B reorderings). Each coefficient is twice the seconds per unit of its own term,
#' measured in the case its term dominates (L1, `docs/qa/workflow-execution/kit/kit-191/lifecycle.md`, run below).
#' @noRd
INTEGRATION_ENRICHMENT_PERMUTATION_COST <- list(a = 5.12e-9, c = 2.13e-7, s = 5.48e-8, run = "45285106025")

#' KIT-191 (VAL-85 (2), ticket 2.3 and 5.4): how each offered test behaved in KIT-183's counted simulation (run
#' 45225854502, package fae77e5f, 800 replicates per cell), per kind of data set (`metabolites`: its metabolomics data
#' set, shown also for lipids, which were not simulated; `genes_proteins`: its proteomics and transcriptomics data
#' sets), number of biological samples and measure. Error rates are shares of null sets with an unadjusted p-value of
#' 0.05 or less (`sprintf("%.1f", 100 * x)`); power is the share of planted sets called at BH <= 0.05 within the call
#' in the right direction (`"%.2f"`, or `"%.3f"` when the largest of the range is below 0.1). Measures: A unrelated
#' sets against values unrelated to the data; B sets of the model's most variable unrelated features, same values; C
#' unrelated sets, main factor; D correlated unrelated sets (0.3), main factor; E weaker factors, largest; F at least one false call in a result; C3
#' identifiers carrying 2 or 3 unrelated features; G, H, I power. Regenerated from the committed tables by
#' `docs/qa/workflow-execution/kit/kit-191/evidence-k191.R` (U14).
#' @noRd
INTEGRATION_ENRICHMENT_TEST_EVIDENCE <- local({
    rows <- matrix(c(
        "metabolites", "camera", "12", "A", "3.4 to 4.5 % (largest: 95 % interval 3.7 to 5.3 %)",
        "metabolites", "camera", "12", "B", "4.5 % (largest: 95 % interval 4.1 to 4.9 %)",
        "metabolites", "camera", "12", "C", "0.4 to 4.4 %",
        "metabolites", "camera", "12", "D", "0.6 %",
        "metabolites", "camera", "12", "E", "6.7 % (95 % interval 5.5 to 7.9 %)",
        "metabolites", "camera", "12", "F", "2.2 to 2.5 %",
        "metabolites", "camera", "12", "C3", "4.6 %",
        "metabolites", "camera", "12", "I", "0.020 to 0.022",
        "metabolites", "camera_floor", "12", "A", "1.7 to 3.6 % (largest: 95 % interval 2.7 to 4.5 %)",
        "metabolites", "camera_floor", "12", "B", "2.2 % (largest: 95 % interval 1.9 to 2.5 %)",
        "metabolites", "camera_floor", "12", "C", "0.1 to 2.3 %",
        "metabolites", "camera_floor", "12", "D", "0.5 %",
        "metabolites", "camera_floor", "12", "E", "6.7 % (95 % interval 5.5 to 7.9 %)",
        "metabolites", "camera_floor", "12", "F", "0.1 to 0.4 %",
        "metabolites", "camera_floor", "12", "C3", "2.1 %",
        "metabolites", "camera_floor", "12", "I", "0.001 to 0.002",
        "metabolites", "permutation", "12", "A", "4.2 to 5.2 % (largest: 95 % interval 4.2 to 6.3 %)",
        "metabolites", "permutation", "12", "B", "4.9 % (largest: 95 % interval 4.5 to 5.3 %)",
        "metabolites", "permutation", "12", "C", "0.6 to 4.7 %",
        "metabolites", "permutation", "12", "D", "0.6 %",
        "metabolites", "permutation", "12", "E", "8.6 % (95 % interval 7.2 to 9.9 %)",
        "metabolites", "permutation", "12", "F", "3.2 to 4.2 %",
        "metabolites", "permutation", "12", "C3", "5.0 %",
        "metabolites", "permutation", "12", "I", "0.010",
        "metabolites", "gsea", "12", "A", "3.2 to 3.9 % (largest: 95 % interval 3.7 to 4.2 %); terms whose features vary together: 8.6 to 28.7 %",
        "metabolites", "gsea", "12", "B", "3.2 % (largest: 95 % interval 2.9 to 3.6 %)",
        "metabolites", "gsea", "12", "C", "1.8 to 4.3 %; terms whose features vary together: 4.4 to 23.6 %",
        "metabolites", "gsea", "12", "D", "13.5 %",
        "metabolites", "gsea", "12", "E", "34.4 % (95 % interval 32.1 to 36.6 %)",
        "metabolites", "gsea", "12", "F", "4.2 to 4.4 %",
        "metabolites", "gsea", "12", "C3", "6.5 %",
        "metabolites", "gsea", "12", "I", "0.010 to 0.013",
        "genes_proteins", "camera", "12", "A", "2.2 to 6.6 % (largest: 95 % interval 5.8 to 7.4 %)",
        "genes_proteins", "camera", "12", "B", "9.4 to 10.1 % (largest: 95 % interval 9.5 to 10.7 %)",
        "genes_proteins", "camera", "12", "C", "0.4 to 4.2 %",
        "genes_proteins", "camera", "12", "D", "0.5 to 0.6 %",
        "genes_proteins", "camera", "12", "E", "12.8 % (95 % interval 11.8 to 13.8 %)",
        "genes_proteins", "camera", "12", "F", "1.9 to 2.8 %",
        "genes_proteins", "camera", "12", "G", "0.60 to 0.62",
        "genes_proteins", "camera", "12", "H", "0.99 to 1.00",
        "genes_proteins", "camera_floor", "12", "A", "1.1 to 5.1 % (largest: 95 % interval 4.5 to 5.7 %)",
        "genes_proteins", "camera_floor", "12", "B", "5.4 to 5.5 % (largest: 95 % interval 4.8 to 6.1 %)",
        "genes_proteins", "camera_floor", "12", "C", "0.1 to 1.8 %",
        "genes_proteins", "camera_floor", "12", "D", "0.5 to 0.6 %",
        "genes_proteins", "camera_floor", "12", "E", "12.8 % (95 % interval 11.8 to 13.8 %)",
        "genes_proteins", "camera_floor", "12", "F", "0.0 to 0.1 %",
        "genes_proteins", "camera_floor", "12", "G", "0.47 to 0.50",
        "genes_proteins", "camera_floor", "12", "H", "0.99",
        "genes_proteins", "permutation", "12", "A", "4.8 to 5.3 % (largest: 95 % interval 4.6 to 6.0 %)",
        "genes_proteins", "permutation", "12", "B", "4.9 to 5.3 % (largest: 95 % interval 4.8 to 5.7 %)",
        "genes_proteins", "permutation", "12", "C", "0.4 to 4.4 %",
        "genes_proteins", "permutation", "12", "D", "0.5 to 0.8 %",
        "genes_proteins", "permutation", "12", "E", "12.7 % (95 % interval 11.8 to 13.7 %)",
        "genes_proteins", "permutation", "12", "F", "2.8 to 4.9 %",
        "genes_proteins", "permutation", "12", "G", "0.39 to 0.52",
        "genes_proteins", "permutation", "12", "H", "0.80 to 0.96",
        "genes_proteins", "gsea", "12", "A", "3.9 to 5.5 % (largest: 95 % interval 4.9 to 6.0 %); terms whose features vary together: 28.3 to 62.9 %",
        "genes_proteins", "gsea", "12", "B", "4.1 to 6.1 % (largest: 95 % interval 5.6 to 6.6 %)",
        "genes_proteins", "gsea", "12", "C", "1.8 to 5.1 %; terms whose features vary together: 21.8 to 57.7 %",
        "genes_proteins", "gsea", "12", "D", "40.2 to 43.0 %",
        "genes_proteins", "gsea", "12", "E", "60.1 % (95 % interval 59.0 to 61.2 %)",
        "genes_proteins", "gsea", "12", "F", "2.6 to 7.1 %",
        "genes_proteins", "gsea", "12", "G", "0.63 to 0.72",
        "genes_proteins", "gsea", "12", "H", "1.00",
        "metabolites", "camera", "6", "A", "2.0 to 3.7 % (largest: 95 % interval 3.1 to 4.3 %)",
        "metabolites", "camera", "6", "B", "3.8 % (largest: 95 % interval 3.4 to 4.1 %)",
        "metabolites", "camera", "6", "I", "0.001 to 0.002",
        "metabolites", "camera_floor", "6", "A", "0.4 to 2.2 % (largest: 95 % interval 1.5 to 2.9 %)",
        "metabolites", "camera_floor", "6", "B", "0.3 % (largest: 95 % interval 0.2 to 0.4 %)",
        "metabolites", "camera_floor", "6", "I", "0.000",
        "metabolites", "permutation", "6", "A", "4.4 to 5.0 % (largest: 95 % interval 3.9 to 6.1 %)",
        "metabolites", "permutation", "6", "B", "5.0 % (largest: 95 % interval 4.6 to 5.4 %)",
        "metabolites", "permutation", "6", "I", "0.001 to 0.003",
        "metabolites", "gsea", "6", "A", "4.5 to 4.6 % (largest: 95 % interval 4.3 to 4.8 %); terms whose features vary together: 9.2 to 33.4 %",
        "metabolites", "gsea", "6", "B", "4.2 % (largest: 95 % interval 3.9 to 4.6 %)",
        "metabolites", "gsea", "6", "I", "0.007",
        "genes_proteins", "camera", "6", "A", "2.5 to 5.0 % (largest: 95 % interval 4.4 to 5.6 %)",
        "genes_proteins", "camera", "6", "B", "8.7 to 9.9 % (largest: 95 % interval 9.3 to 10.5 %)",
        "genes_proteins", "camera", "6", "G", "0.05 to 0.13",
        "genes_proteins", "camera", "6", "H", "0.23 to 0.44",
        "genes_proteins", "camera_floor", "6", "A", "0.3 to 4.1 % (largest: 95 % interval 3.6 to 4.7 %)",
        "genes_proteins", "camera_floor", "6", "B", "1.9 to 2.7 % (largest: 95 % interval 2.4 to 3.1 %)",
        "genes_proteins", "camera_floor", "6", "G", "0.000 to 0.001",
        "genes_proteins", "camera_floor", "6", "H", "0.00 to 0.12",
        "genes_proteins", "permutation", "6", "A", "4.8 to 5.3 % (largest: 95 % interval 4.8 to 5.8 %)",
        "genes_proteins", "permutation", "6", "B", "5.0 to 5.3 % (largest: 95 % interval 4.8 to 5.9 %)",
        "genes_proteins", "permutation", "6", "G", "0.003 to 0.008",
        "genes_proteins", "permutation", "6", "H", "0.006 to 0.019",
        "genes_proteins", "gsea", "6", "A", "4.5 to 5.2 % (largest: 95 % interval 4.7 to 5.7 %); terms whose features vary together: 30.3 to 64.7 %",
        "genes_proteins", "gsea", "6", "B", "5.9 to 6.2 % (largest: 95 % interval 5.7 to 6.7 %)",
        "genes_proteins", "gsea", "6", "G", "0.38 to 0.45",
        "genes_proteins", "gsea", "6", "H", "0.95 to 0.99",
        "metabolites", "camera", "20", "A", "4.1 to 5.4 % (largest: 95 % interval 4.3 to 6.5 %)",
        "metabolites", "camera", "20", "B", "5.2 % (largest: 95 % interval 4.8 to 5.7 %)",
        "metabolites", "camera", "20", "I", "0.075 to 0.078",
        "metabolites", "camera_floor", "20", "A", "3.0 to 5.1 % (largest: 95 % interval 4.0 to 6.2 %)",
        "metabolites", "camera_floor", "20", "B", "3.6 % (largest: 95 % interval 3.2 to 4.0 %)",
        "metabolites", "camera_floor", "20", "I", "0.025",
        "metabolites", "permutation", "20", "A", "4.7 to 5.8 % (largest: 95 % interval 4.6 to 6.9 %)",
        "metabolites", "permutation", "20", "B", "5.0 % (largest: 95 % interval 4.5 to 5.4 %)",
        "metabolites", "permutation", "20", "I", "0.019 to 0.023",
        "metabolites", "gsea", "20", "A", "3.6 to 4.0 % (largest: 95 % interval 3.8 to 4.3 %); terms whose features vary together: 8.1 to 27.7 %",
        "metabolites", "gsea", "20", "B", "3.3 % (largest: 95 % interval 2.9 to 3.6 %)",
        "metabolites", "gsea", "20", "I", "0.018 to 0.019",
        "genes_proteins", "camera", "20", "A", "1.9 to 6.4 % (largest: 95 % interval 5.7 to 7.1 %)",
        "genes_proteins", "camera", "20", "B", "8.3 to 10.3 % (largest: 95 % interval 9.3 to 11.4 %)",
        "genes_proteins", "camera", "20", "G", "0.88 to 0.90",
        "genes_proteins", "camera", "20", "H", "1.00",
        "genes_proteins", "camera_floor", "20", "A", "1.4 to 6.4 % (largest: 95 % interval 5.7 to 7.1 %)",
        "genes_proteins", "camera_floor", "20", "B", "5.5 to 7.2 % (largest: 95 % interval 6.3 to 8.1 %)",
        "genes_proteins", "camera_floor", "20", "G", "0.85 to 0.88",
        "genes_proteins", "camera_floor", "20", "H", "1.00",
        "genes_proteins", "permutation", "20", "A", "4.5 to 5.3 % (largest: 95 % interval 4.8 to 5.8 %)",
        "genes_proteins", "permutation", "20", "B", "4.9 to 5.1 % (largest: 95 % interval 4.4 to 5.9 %)",
        "genes_proteins", "permutation", "20", "G", "0.68 to 0.84",
        "genes_proteins", "permutation", "20", "H", "0.99 to 1.00",
        "genes_proteins", "gsea", "20", "A", "3.6 to 5.1 % (largest: 95 % interval 4.6 to 5.6 %); terms whose features vary together: 28.6 to 62.4 %",
        "genes_proteins", "gsea", "20", "B", "4.2 to 5.9 % (largest: 95 % interval 5.5 to 6.4 %)",
        "genes_proteins", "gsea", "20", "G", "0.84 to 0.90",
        "genes_proteins", "gsea", "20", "H", "1.00"
    ), ncol = 5L, byrow = TRUE)
    applies <- c(
        A = paste("C0, C1, C2 (gsea: C0, C2, with correlated sets C1 after the semicolon) against values unrelated to the",
            "data (F_ind), over the data sets of the kind; the 95 % interval of the largest cell"),
        B = "C4 (sets of the model's selected, zero-loading features) against values unrelated to the data (F_ind)",
        C = "C0, C1, C2 (gsea: C0, C2, with C1 after the semicolon) on the main factor (F_main)",
        D = "C1 at a correlation of 0.3 on the main factor (F_main)",
        E_genes_proteins = paste("C4, C4b, C1-out on F_weak and F_none, the largest cell; gsea's figure is C1-out (members",
            "the model did not use)"),
        E_metabolites = paste("C4, C4b on F_weak and F_none, the largest cell; metabolites: C4 and C4b only (no C1-out set",
            "was formed), every test's figure C4b"),
        F = "familywise: at least one false call among a result's C0 and C2 sets, on F_ind and F_main",
        C3 = "C3 (identifiers carrying 2 or 3 unrelated features) against values unrelated to the data (F_ind)",
        power = paste("power at BH <= 0.05 within result tables of about 87 terms (metabolites, 12 % truly linked) or 119",
            "to 152 terms (genes and proteins, 17 to 20 %); in larger tables with fewer linked terms every test finds",
            "fewer, the permutation test most (expected, not measured: BH's step-up and the permutation's floor)"))
    measure <- rows[, 4L]
    key <- ifelse(measure %in% c("G", "H", "I"), "power", ifelse(measure == "E", paste0("E_", rows[, 1L]), measure))
    source <- ifelse(measure %in% c("G", "H", "I"), "s/power.tsv", ifelse(measure == "F", "s/familywise.tsv",
        "s/error-rates.tsv"))
    data.frame(kind = rows[, 1L], test = rows[, 2L], samples = as.integer(rows[, 3L]), measure = measure,
        value_text = rows[, 5L], applies_to = unname(applies[key]),
        source = paste("Simulation, run 45225854502,", source), stringsAsFactors = FALSE)
})

#' KIT-191: the canonical settings text of a correlated test (`test_settings`, declared in its identity).
#' @param test The test.
#' @param p The resolved settings (`seed`, `permutations`; the permutation test only).
#' @noRd
integrationEnrichmentTestSettingsText <- function(test, p) {
    if (identical(test, "permutation")) {
        return(sprintf(INTEGRATION_ENRICHMENT_PERMUTATION_SETTINGS, as.integer(p$permutations), as.integer(p$seed)))
    }
    INTEGRATION_ENRICHMENT_TEST_SETTINGS[[test]]
}

#' KIT-183: the correlated tests' declaration and product schema.
#' @noRd
INTEGRATION_ENRICHMENT_CORRELATED_OPERATION <- "integration_enrichment_correlated"
INTEGRATION_ENRICHMENT_CORRELATED_SCHEMA <- "multischolar.integration_enrichment_correlated.v1"

#' KIT-183: the smallest number of biological samples at which the test of record's error rate was checked (6.5);
#' below it the tab shows the few-samples sentence.
#' @noRd
INTEGRATION_ENRICHMENT_CHECKED_SAMPLES <- 11L

#' KIT-183: the test of record for a data set of `n_samples` biological samples (outcome O1 of the ticket's
#' simulation: `camera` whatever the number).
#' @param n_samples The data set's number of biological samples (S_d).
#' @return `"camera"`.
#' @noRd
integrationEnrichmentTestOfRecord <- function(n_samples) "camera"

#' The enrichment's settings with their defaults (KIT-141; INT-18, INT-19), each with what settled it (`settled_by`).
#' KIT-267 (VAL-310): the owner confirmed the eight defaults chosen in KIT-141 on 2026-11-26; the STRING false discovery
#' rate and rank direction were decided as recorded best practice. None awaits a decision, so none is marked unconfirmed.
#' @return Named list by setting: `default`, `choices` (NULL for a number or a free value), `settled_by`.
#' @noRd
integrationEnrichmentParameterSpec <- function() {
    ranked <- "Chosen 2026-11-21; decided 2026-11-26 (the ranked list)"
    pathways <- paste("Chosen 2026-11-21; decided 2026-11-26 (KEGG and",
        "Reactome rules)")
    string <- "Decided 2026-11-20 as recorded best practice (the STRING ranked enrichment client)"
    list(
        # The correlation of each feature with the factor over the biological samples (pairwise complete).
        correlation_method = list(default = "pearson", choices = c("pearson", "spearman"), settled_by = ranked),
        # A feature needs a value in at least this many of the model's biological samples to be ranked.
        min_samples = list(default = 5L, choices = NULL, type = "whole", settled_by = ranked),
        # STRING: the species (NCBI taxon), the false discovery rate of the terms it reports, the rank direction
        # (`ge_enrichment_rank_direction`, as STRING's own example: -1).
        string_species = list(default = 9606L, choices = NULL, type = "whole",
            settled_by = "Human (9606), as the starting value; decided 2026-11-26"),
        string_fdr = list(default = 0.05, choices = NULL, type = "number", settled_by = string),
        string_rank_direction = list(default = -1L, choices = NULL, type = "whole", settled_by = string),
        # KEGG and Reactome: the organism, the pathway sizes tested (measured, mapped members), the seed of the test.
        kegg_organism = list(default = "hsa", choices = NULL, type = "text", settled_by = pathways),
        reactome_organism = list(default = "Homo sapiens", choices = NULL, type = "text", settled_by = pathways),
        min_set_size = list(default = 5L, choices = NULL, type = "whole", settled_by = pathways),
        max_set_size = list(default = 500L, choices = NULL, type = "whole", settled_by = pathways),
        # The seed of the pre-ranked and (KIT-191) permutation tests; the correlation-adjusted tests use none.
        seed = list(default = 20261121L, choices = NULL, type = "whole", settled_by = pathways),
        # KIT-183: KEGG, Reactome (and Gene Ontology): the test; absent, the test of record for the data set
        # (`integrationEnrichmentTestOfRecord()`); STRING ignores it. KIT-191: four tests offered (VAL-85 (2)).
        test = list(default = NULL, choices = INTEGRATION_ENRICHMENT_TESTS_OFFERED, type = "text",
            default_text = paste("the test of record for the data set (camera); or camera_floor, permutation or gsea"),
            settled_by = "Project decisions, and a simulation (run 45225854502)"),
        # KIT-191 (D1): the permutation test's number of random reorderings of the factor's values.
        permutations = list(default = INTEGRATION_ENRICHMENT_PERMUTATIONS[[1L]], choices = INTEGRATION_ENRICHMENT_PERMUTATIONS,
            type = "whole", default_text = "1000 (or 10000; the permutation test only)", settled_by = "Project decisions on the permutation test"),
        # KIT-184 (VAL-62, VAL-160): "Adjust for removed RUV factors", for the tests that have a design (camera,
        # camera_floor): the unwanted factors the RUV correction removed from the data set go into the test's design.
        # Off unless chosen, whatever the model was trained on (the owner's decision after the counted simulation).
        adjust_ruv_factors = list(default = FALSE, choices = c(TRUE, FALSE), type = "flag",
            default_text = "no (optional: yes adds the unwanted factors the RUV correction removed to the test's model)",
            settled_by = "Decided after a counted simulation: off unless chosen"))
}

#' Resolve and check an enrichment request against the model (KIT-141). Refused in plain words
#' (`integration_enrichment_parameters_invalid`): an unknown setting (the STRING key is never a setting), a factor or
#' data set the model lacks, a database the data set's omic is not enriched against, a metabolite or lipid data set
#' without its identifier column, a number out of range.
#' @param parameters `factor`, `view`, `database`, for metabolites and lipids `id_column`, and any setting of
#'   `integrationEnrichmentParameterSpec()` (absent ones take their default).
#' @param value The model product.
#' @param object The inputs state with `features` and `inputs`.
#' @param n_samples KIT-183: the data set's number of biological samples, for the test of record
#'   (`integrationEnrichmentTestOfRecord()`); NA when not known.
#' @param model_parameters KIT-184: the model's resolved parameters (`input_matrix`, the sample match); NULL is read as
#'   a model trained on the values before RUV.
#' @return The resolved settings, with `omic` and `id_type`; KIT-183: `test` (NA for STRING, which ignores it) and
#'   `test_ignored` (TRUE when a test was given for STRING); KIT-184: `adjust_ruv_factors` (resolved, for a test that
#'   has a design; NULL otherwise), `covariates` and `design_covariates` (`integrationResolveEnrichmentCovariates()`).
#' @noRd
integrationResolveEnrichmentParameters <- function(parameters, value, object, n_samples = NA_integer_,
    model_parameters = NULL) {
    invalid <- function(detail) integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", detail)
    spec <- integrationEnrichmentParameterSpec()
    known <- c("factor", "view", "database", "id_column", names(spec))
    unknown <- setdiff(names(parameters), known)
    if (length(unknown)) invalid(sprintf("these are not enrichment settings: %s", paste(unknown, collapse = ", ")))
    one <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    factors <- setdiff(names(value$factors), "biological_sample")
    views <- names(value$weights)
    p <- list(factor = parameters$factor, view = parameters$view, database = parameters$database)
    if (!one(p$factor) || !p$factor %in% factors) invalid(sprintf("the factor must be one of %s", paste(factors, collapse = ", ")))
    if (!one(p$view) || !p$view %in% views) invalid(sprintf("the data set must be one of %s", paste(views, collapse = ", ")))
    p$omic <- integrationViewOmics(object)[[p$view]]
    allowed <- INTEGRATION_ENRICHMENT_DATABASES[[p$omic]]
    if (!one(p$database) || !p$database %in% allowed) {
        invalid(sprintf("the data set %s can be enriched against %s", p$view, paste(allowed, collapse = " or ")))
    }
    for (name in names(spec)) {
        given <- parameters[[name, exact = TRUE]]
        p[name] <- list(if (is.null(given)) spec[[name]]$default else given)
    }
    whole <- function(x, lower, upper) is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x) && x >= lower &&
        x <= upper
    if (!one(p$correlation_method) || !p$correlation_method %in% spec$correlation_method$choices) {
        invalid("the correlation must be pearson or spearman")
    }
    if (!whole(p$min_samples, 3, 1e6)) invalid("the smallest number of samples per feature must be a whole number of 3 or more")
    if (!whole(p$string_species, 1, 1e9)) invalid("the species must be a STRING species number, such as 9606")
    if (!(is.numeric(p$string_fdr) && length(p$string_fdr) == 1L && !is.na(p$string_fdr) && p$string_fdr > 0 &&
        p$string_fdr <= 1)) invalid("the STRING false discovery rate must be above 0 and at most 1")
    if (!whole(p$string_rank_direction, -1, 1)) invalid("the STRING rank direction must be -1, 0 or 1")
    if (!one(p$kegg_organism) || !grepl("^[a-z]{3,4}$", p$kegg_organism)) {
        invalid("the KEGG organism must be a KEGG organism code, such as hsa")
    }
    if (!one(p$reactome_organism)) invalid("the Reactome organism must be named, such as Homo sapiens")
    if (!whole(p$min_set_size, 5, 1e6) || !whole(p$max_set_size, p$min_set_size, 1e6)) {
        invalid("the pathway sizes must be whole numbers, the smallest at least 5 and not above the largest")
    }
    if (!whole(p$seed, 0, .Machine$integer.max)) invalid("the seed must be a whole number")
    if (!whole(p$permutations, 1, 1e6) || !p$permutations %in% spec$permutations$choices) {
        invalid("the number of reorderings of the permutation test must be 1000 or 10000")
    }
    p$permutations <- as.integer(p$permutations)
    p$min_samples <- as.integer(p$min_samples)
    p$string_species <- as.integer(p$string_species)
    p$string_rank_direction <- as.integer(p$string_rank_direction)
    p$min_set_size <- as.integer(p$min_set_size)
    p$max_set_size <- as.integer(p$max_set_size)
    p$seed <- as.integer(p$seed)
    p$id_type <- switch(p$database, string = INTEGRATION_ENRICHMENT_ID_TYPES[[p$omic]][[1L]], kegg = "kegg",
        reactome = "chebi")
    p$id_column <- NA_character_
    # KIT-433: STRING with the reference organism route (the column KIT-167's mapping writes). Any other `id_column` on
    # STRING is ignored as before, so existing requests keep their settings and their identity.
    if (identical(p$database, "string") && identical(parameters[["id_column", exact = TRUE]],
        INTEGRATION_ENRICHMENT_REFERENCE_COLUMN)) {
        integrationEnrichmentReferenceOrganism(object@features[[p$view]], p$string_species)
        p$id_column <- INTEGRATION_ENRICHMENT_REFERENCE_COLUMN
        p$id_type <- "reference"
    }
    if (p$database %in% c("kegg", "reactome")) {
        column <- parameters$id_column
        features <- object@features[[p$view]]
        if (!one(column) || !column %in% setdiff(names(features), "feature_id")) {
            invalid(sprintf("choose the column of the %s feature table that holds the %s identifiers", p$view,
                if (p$database == "kegg") "KEGG compound" else "ChEBI"))
        }
        p$id_column <- column
    }
    # KIT-183: STRING has one test, its own, and ignores the setting (never a refusal: the workbook and the replay
    # keep working whatever they send); KEGG and Reactome take the test given, or the test of record.
    if (identical(p$database, "string")) {
        p$test_ignored <- !is.null(p$test)
        p$test <- NA_character_
    } else {
        p$test_ignored <- FALSE
        if (!is.null(p$test) && (!one(p$test) || !p$test %in% INTEGRATION_ENRICHMENT_TESTS)) {
            invalid(paste("the test must be camera (the correlation-adjusted test), camera_floor (the same, negative",
                "correlations counted as zero), permutation (the permutation test) or gsea (the pre-ranked test)"))
        } else if (!is.null(p$test) && !p$test %in% INTEGRATION_ENRICHMENT_TESTS_OFFERED) {
            integrationEnrichmentRefuse("integration_enrichment_test_not_offered",
                values = list("the correlation-adjusted test with an assumed correlation is not offered in this release"))
        }
    }
    # KIT-184 (VAL-62): the adjustment for removed RUV factors, resolved before the test of record, which is asked with
    # the samples left after one per removed factor (n_eq; 5.1 step 3). An absent test is the test of record, which has
    # a design whatever the number of samples.
    p <- integrationResolveEnrichmentCovariates(p, model_parameters, object, value)
    if (!identical(p$database, "string") && is.null(p$test)) {
        removed <- if (is.null(p$covariates)) 0L else ncol(p$covariates$covariates)
        p$test <- integrationEnrichmentTestOfRecord(n_samples - removed)
    }
    p
}

#' Resolve the setting `adjust_ruv_factors` of a request (KIT-184 5.7; VAL-62, VAL-160). A value other than TRUE or
#' FALSE is refused. STRING drops the setting. With the pre-ranked or the permutation test, which have no design, TRUE
#' is refused and nothing is kept. For a test that has a design (`INTEGRATION_ENRICHMENT_DESIGN_TESTS`; an absent test
#' is the test of record), absent is FALSE whatever the model was trained on (VAL-160: the adjustment is off unless
#' chosen); with TRUE the data set's removed factors are prepared (`integrationEnrichmentRemovedFactors()`, which
#' refuses a data set without usable factors); with FALSE the run is the test without covariates, untouched. No value
#' of the setting reads the corrected values: both forms test the values before RUV.
#' @param p The settings resolved so far (`database`, `view`, `test` as given or NULL, `adjust_ruv_factors` as given).
#' @param model_parameters The model's resolved parameters, or NULL.
#' @param object The inputs state (`design_matrix`, `inputs`; the data sets' column names).
#' @param value The model product (its biological samples).
#' @return `p` with `adjust_ruv_factors` (TRUE, FALSE, or NULL where the setting does not apply), `covariates`
#'   (`list(covariates, detail)`, or absent) and `design_covariates` (`"none"`, or the canonical text
#'   `"ruv_removed:k=<q>:input=<sha256 of the removed factors' file>"` the correlated declaration declares).
#' @noRd
integrationResolveEnrichmentCovariates <- function(p, model_parameters, object, value) {
    given <- p$adjust_ruv_factors
    p["adjust_ruv_factors"] <- list(NULL)
    p$design_covariates <- "none"
    if (identical(p$database, "string")) return(p)
    if (!is.null(given) && !(is.logical(given) && length(given) == 1L && !is.na(given))) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "'Adjust for removed RUV factors' is switched on or off")
    }
    if (!is.null(p$test) && !p$test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) {
        if (isTRUE(given)) {
            integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", if (identical(p$test, "permutation"))
                "the permutation test as offered has no model the removed factors could enter" else
                "the pre-ranked test has no model that the removed factors could enter")
        }
        return(p)
    }
    adjust <- isTRUE(given)
    p$adjust_ruv_factors <- adjust
    if (adjust) {
        p$covariates <- integrationEnrichmentRemovedFactors(object, value, model_parameters, p$view)
        p$design_covariates <- sprintf("ruv_removed:k=%d:input=%s", ncol(p$covariates$covariates),
            p$covariates$detail$input_sha256)
    }
    p
}

#' The covariates of a data set's design (KIT-184 5.3): the unwanted factors the RUV correction removed from it,
#' as the inputs state holds them by run (`inputs[[omic]]$removed_factors[[view]]`), averaged per biological sample by
#' the values' own function (`integrationAverageRuns`) with the model's sample match applied and the runs matched by
#' their ids; restricted to the data set's biological samples (S_d); centred and reduced to an orthonormal basis (the
#' left singular vectors whose singular value is above `INTEGRATION_ENRICHMENT_COVARIATE_TOLERANCE`, each with its
#' entry of largest absolute value positive), so that a removed direction that only separated the runs of one
#' biological sample costs no degree of freedom and no direction above the bound is dropped. Refused in plain words
#' (`integration_enrichment_removed_factors_missing`; the same words whatever the model was trained on, since the
#' adjustment is only ever asked for): a data set to which the omic applied no RUV; an input saved without the factors;
#' factors that could not be determined.
#' @param object The inputs state (`design_matrix`, `inputs`; the data sets' column names).
#' @param value The model product (its biological samples).
#' @param model_parameters The model's resolved parameters (`input_matrix`, the sample match), or NULL.
#' @param view The data set.
#' @return `list(covariates, detail)`: `covariates` a numeric matrix, S_d (row names, the model's order) by `ruv_W1` to
#'   `ruv_Wq` (q can be 0); `detail` `list(source, k_declared, k_input, k_design, status, share, features, input_sha256,
#'   covariates_sha256)`.
#' @noRd
integrationEnrichmentRemovedFactors <- function(object, value, model_parameters, view) {
    omic <- integrationViewOmics(object)[[view]]
    input <- object@inputs[[omic]]
    entry <- Filter(function(item) identical(item$name, view), input$manifest$views)
    entry <- if (length(entry)) entry[[1L]]
    refuseMissing <- function(form, values) integrationEnrichmentRefuse("integration_enrichment_removed_factors_missing",
        values = values, form = form, view = view, omic = omic)
    if (is.null(entry$corrected_matrix_file)) refuseMissing("no_ruv", list(view, omic))
    held <- input$removed_factors[[view]]
    if (is.null(held)) {
        record <- entry$removed_factors
        if (is.list(record) && identical(record$status, "not_determined")) {
            refuseMissing("undetermined", list(view, as.character(record$reason %||% "no reason was recorded")))
        }
        refuseMissing(NULL, list(view, omic, omic))
    }
    factors <- held$factors
    design <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    rows <- design[design$omic == omic, , drop = FALSE]
    runs <- names(object@views[[view]])[-1L]
    key <- rows$biological_sample[match(runs, rows$run)]
    at <- if (is.matrix(factors)) match(runs, rownames(factors)) else NA_integer_
    if (anyNA(key) || anyNA(at)) {
        integrationRefuse(sprintf("the removed factors of data set %s do not list its runs", view), "integration_input_invalid")
    }
    samples <- integrationEnrichmentViewSamples(object, value, model_parameters, view)
    averaged <- t(integrationAverageRuns(t(factors[at, , drop = FALSE]), key))[samples, , drop = FALSE]
    centred <- sweep(averaged, 2L, colMeans(averaged))
    decomposition <- svd(centred, nv = 0L)
    basis <- decomposition$u[, decomposition$d > INTEGRATION_ENRICHMENT_COVARIATE_TOLERANCE, drop = FALSE]
    for (j in seq_len(ncol(basis))) if (basis[which.max(abs(basis[, j])), j] < 0) basis[, j] <- -basis[, j]
    dimnames(basis) <- list(samples, if (ncol(basis)) paste0("ruv_W", seq_len(ncol(basis))))
    list(covariates = basis, detail = list(source = "ruv_removed", k_declared = as.integer(held$k_declared),
        k_input = as.integer(held$k), k_design = ncol(basis), status = as.character(held$status),
        share = as.numeric(held$share), features = as.integer(held$features), input_sha256 = as.character(held$sha256),
        covariates_sha256 = integrationEnrichmentTableSha256(data.frame(biological_sample = samples, basis,
            stringsAsFactors = FALSE))))
}

#' The share of a factor's variance the removed factors explain, adjusted for their number (KIT-184 5.5): 1 - (1 -
#' R2)(n - 1)/(n - 1 - q), the adjusted R-squared of the regression of the factor on an intercept and the q removed
#' factors over n biological samples. The overlap sentence is shown from 0.5.
#' @param r2 The R-squared (`design_detail$factor_r2`).
#' @param n,q The biological samples and the removed factors in the design.
#' @noRd
integrationEnrichmentAdjustedShare <- function(r2, n, q) 1 - (1 - r2) * (n - 1) / (n - 1 - q)

#' The direction of a factor (INT-18; `INTEGRATION_ENRICHMENT_DIRECTION_RULE`): +1 or -1 so that the weight of
#' largest absolute value over every data set of the model is positive. The weights are read one data set at a time.
#' @param manager,value The store's owner and the model product.
#' @param factor The factor.
#' @return `list(rule, sign, view, feature_id, weight)`.
#' @noRd
integrationEnrichmentFactorDirection <- function(manager, value, factor) {
    best <- list(weight = 0, view = NA_character_, feature_id = NA_character_)
    for (view in names(value$weights)) {
        w <- integrationModelViewTable(manager, value, "weights", view)
        x <- w[[factor]]
        if (!length(x) || all(is.na(x))) next
        i <- which.max(abs(x))
        if (abs(x[[i]]) > abs(best$weight)) best <- list(weight = x[[i]], view = view, feature_id = as.character(w$feature_id[[i]]))
    }
    list(rule = INTEGRATION_ENRICHMENT_DIRECTION_RULE, sign = if (isTRUE(best$weight < 0)) -1L else 1L,
        view = best$view, feature_id = best$feature_id, weight = best$weight)
}

#' Each feature's correlation with the factor (INT-18), pairwise complete: over the samples where both are observed.
#' A feature with fewer than `min_samples` such samples, or without spread there, gets no correlation.
#' @param x Features x samples (the samples in the order of `f`).
#' @param f The factor's values, oriented.
#' @param method `pearson` or `spearman`.
#' @param min_samples The smallest number of samples.
#' @return `data.frame(n_samples, correlation, status)`; `status` `ranked`, `too_few_samples` or `no_variation`.
#' @noRd
integrationEnrichmentCorrelations <- function(x, f, method, min_samples) {
    out <- lapply(seq_len(nrow(x)), function(i) {
        ok <- !is.na(x[i, ]) & !is.na(f)
        n <- sum(ok)
        if (n < min_samples) return(list(n, NA_real_, "too_few_samples"))
        a <- x[i, ok]
        if (!(stats::var(a) > 0) || !(stats::var(f[ok]) > 0)) return(list(n, NA_real_, "no_variation"))
        list(n, stats::cor(a, f[ok], method = method), "ranked")
    })
    data.frame(n_samples = vapply(out, \(r) as.integer(r[[1L]]), integer(1)),
        correlation = vapply(out, \(r) as.numeric(r[[2L]]), numeric(1)),
        status = vapply(out, \(r) r[[3L]], character(1)), stringsAsFactors = FALSE)
}

#' Rank every measured feature of a data set by its correlation with a factor (INT-18): the data set is read from the
#' inputs state in row pages (`integrationStateViewPages`, at most 10,000 features at a time; never whole); the runs of
#' each biological sample averaged as the model does (`integrationAverageRuns`, the model's sample match applied); the
#' model's biological samples only; internal standards left out when the model left them out; the factor oriented by
#' `integrationEnrichmentFactorDirection()`. Every feature is kept in the table with its status.
#' @param object The inputs state (`features`, `design_matrix`, `inputs`; the data sets' column names).
#' @param manager,source The integration owner and the inputs state's reference.
#' @param value The model product; `model_parameters` its resolved parameters (sample match, internal standards).
#' @param factor,view,method,min_samples The resolved settings.
#' @param pages `function(view, columns, kernel)` (`integrationStateViewPages()`'s form; tests may pass another).
#' @return The ranking product: `schema`, `factor`, `view`, `omic`, `method`, `min_samples`, `direction`, `samples`,
#'   `ranking` (`feature_id`, `n_samples`, `correlation`, `status`), `counts`.
#' @noRd
integrationEnrichmentRank <- function(object, manager, source, value, model_parameters, factor, view, method, min_samples,
    pages = integrationStateViewPages(manager, source)) {
    design <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    omic <- integrationViewOmics(object)[[view]]
    columns <- names(object@views[[view]])
    rows <- design[design$omic == omic, , drop = FALSE]
    key <- rows$biological_sample[match(columns[-1L], rows$run)]
    if (anyNA(key)) integrationRefuse(sprintf("view %s has a run that its omic's design does not list", view), "integration_input_invalid")
    direction <- integrationEnrichmentFactorDirection(manager, value, factor)
    samples <- as.character(value$factors$biological_sample)
    f <- direction$sign * as.numeric(value$factors[[factor]])
    standards <- if (identical(model_parameters$internal_standards, "drop")) integrationInternalStandards(object@features[[view]])
    parts <- list()
    pages(view, columns, function(page, offset) {
        if (!nrow(page)) return(invisible(NULL))
        m <- as.matrix(page[-1L])
        storage.mode(m) <- "double"
        rownames(m) <- as.character(page[[1L]])
        averaged <- integrationAverageRuns(m, key)
        x <- matrix(NA_real_, nrow(m), length(samples))
        here <- intersect(samples, colnames(averaged))
        x[, match(here, samples)] <- averaged[, here, drop = FALSE]
        part <- data.frame(feature_id = rownames(m), integrationEnrichmentCorrelations(x, f, method, min_samples),
            stringsAsFactors = FALSE)
        if (!is.null(standards)) {
            flagged <- standards[offset + seq_len(nrow(m))]
            part$n_samples[flagged] <- NA_integer_
            part$correlation[flagged] <- NA_real_
            part$status[flagged] <- "internal_standard"
        }
        parts[[length(parts) + 1L]] <<- part
        invisible(NULL)
    })
    ranking <- do.call(rbind, parts)
    rownames(ranking) <- NULL
    counts <- list(features = nrow(ranking), ranked = sum(ranking$status == "ranked"),
        too_few_samples = sum(ranking$status == "too_few_samples"), no_variation = sum(ranking$status == "no_variation"),
        internal_standard = sum(ranking$status == "internal_standard"))
    list(schema = INTEGRATION_ENRICHMENT_RANKING_SCHEMA, factor = factor, view = view, omic = omic, method = method,
        min_samples = min_samples, direction = direction, samples = length(samples), ranking = ranking, counts = counts)
}

#' The ranking declaration (KIT-141): product only, on the inputs state; its identity is the state's, the model's entity,
#' the factor, data set, correlation, smallest number of samples and the direction rule. The model's value and
#' parameters are handed to the kernel beside the declared parameters (`model_value`, `model_parameters`).
#' @noRd
integrationEnrichmentRankingOperation <- function() {
    newWorkflowOperation(INTEGRATION_ENRICHMENT_RANKING_OPERATION, "IntegrationViewsData",
        fields = c("features", "design_matrix", "inputs"), unit = "whole_matrix", output_class = NULL,
        parameters = c("model", "factor", "view", "correlation_method", "min_samples", "direction_rule"),
        product_type = "integration.enrichment_ranking", factors = list(product_schema = INTEGRATION_ENRICHMENT_RANKING_SCHEMA),
        kernel = function(object, parameters, store) integrationEnrichmentRank(object, store$manager, store$source,
            parameters$model_value, parameters$model_parameters, parameters$factor, parameters$view,
            parameters$correlation_method, parameters$min_samples))
}

#' The ranked list of a ranking, mapped to the database's identifiers (INT-18, INT-19; `integrationEnrichmentMapIdentifiers`):
#' the ranked features only (every feature with a correlation), each identifier once (several features on one
#' identifier: the one with the largest absolute correlation kept, the first in the data set's order on a tie).
#' @param ranking The ranking product.
#' @param p The resolved settings.
#' @param features The data set's feature table (the identifier column for metabolites and lipids).
#' @noRd
integrationEnrichmentMappedList <- function(ranking, p, features) {
    r <- ranking$ranking[ranking$ranking$status == "ranked", , drop = FALSE]
    ranked <- data.frame(feature_id = r$feature_id, value = r$correlation, stringsAsFactors = FALSE)
    if (p$database %in% c("kegg", "reactome")) {
        integrationEnrichmentMapIdentifiers(ranked, p$omic, p$id_type, as.data.frame(features), p$id_column)
    } else {
        integrationEnrichmentMapIdentifiers(ranked, p$omic, p$id_type)
    }
}

# --- KIT-433: the reference organism route (KIT-167's mapping as the STRING identifier source) ---

#' KIT-433: the reference organism of a data set's reference mapping, and the checks the route needs before anything
#' runs. The data set's feature table must hold the mapping's columns and name exactly one reference by its UniProt
#' proteome id (`reference_upid`); the reference must be one of the shipped ones with a STRING organism, and the STRING
#' species asked for must be that organism. Each failure is its own refusal (`integration_enrichment_reference_route`
#' with a form); no network call is made.
#' @param features The data set's feature table.
#' @param species The STRING species asked for (number or text), or NULL to take the reference's.
#' @return `list(upid, name, release, string_species, string_status, xref, xref_sha256)`.
#' @noRd
integrationEnrichmentReferenceOrganism <- function(features, species = NULL) {
    refuse <- function(form, ...) integrationEnrichmentRefuse("integration_enrichment_reference_route", form = form,
        values = list(...))
    features <- as.data.frame(features)
    upids <- if (all(INTEGRATION_ENRICHMENT_REFERENCE_COLUMNS %in% names(features))) {
        unique(as.character(features$reference_upid[!is.na(features$reference_upid)]))
    } else {
        character()
    }
    if (length(upids) != 1L || !nzchar(upids)) refuse("no_mapping")
    organisms <- readReferenceOrganisms()
    row <- organisms[organisms$uniprot_upid == upids, , drop = FALSE]
    if (nrow(row) != 1L) refuse("supplied")
    if (is.na(row$string_species) || !identical(row$string_status, "available")) refuse("no_string", row$name)
    if (!is.null(species) && !identical(as.character(species), as.character(row$string_species))) {
        refuse("species", row$name, row$string_species, as.character(species))
    }
    xref <- referenceOrganismFiles(upids)$xref
    # I433-03: the settings the mapping was made with, as the writers carry them (one value per column, else NA).
    setting <- function(name) {
        column <- paste0("reference_", name)
        found <- if (column %in% names(features)) unique(as.character(features[[column]][!is.na(features[[column]])])) else
            character()
        if (length(found) == 1L) found else NA_character_
    }
    list(upid = upids, name = row$name, release = row$uniprot_release, string_species = as.character(row$string_species),
        string_status = row$string_status, xref = xref, xref_sha256 = digest::digest(file = xref, algo = "sha256"),
        identity_sha256 = setting("identity_sha256"), coverage = setting("coverage"), evalue = setting("evalue"),
        min_identity = setting("min_identity"))
}

#' KIT-433 (VAL-1010): the average expression of features, the one quantity that chooses between several features on
#' one STRING identifier. Computed before any test and independent of its outcome. The values are the data set's in the
#' inputs state's slot `views` (the slot the ranking reads), read in row pages as the ranking reads them; the runs of a
#' biological sample are averaged (`integrationAverageRuns`); the mean is over the data set's biological samples that
#' have a value for the feature (a missing sample is skipped, never imputed); NA when no sample has a value.
#' @param object The inputs state (`design_matrix`, `inputs`; the data sets' column names).
#' @param manager,source The integration owner and the inputs state's reference.
#' @param value,model_parameters The model product and its resolved parameters (the biological samples, the sample match).
#' @param view The data set.
#' @param feature_ids The features to take.
#' @param pages `function(view, columns, kernel)` (`integrationStateViewPages()`'s form; tests may pass another).
#' @return Named numeric vector, one value per `feature_ids`, NA where none.
#' @noRd
integrationEnrichmentFeatureMeans <- function(object, manager, source, value, model_parameters, view, feature_ids,
    pages = integrationStateViewPages(manager, source)) {
    samples <- integrationEnrichmentViewSamples(object, value, model_parameters, view)
    runs <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    runs <- runs[runs$omic == integrationViewOmics(object)[[view]], , drop = FALSE]
    columns <- names(object@views[[view]])
    key <- runs$biological_sample[match(columns[-1L], runs$run)]
    feature_ids <- as.character(feature_ids)
    means <- stats::setNames(rep(NA_real_, length(feature_ids)), feature_ids)
    pages(view, columns, function(page, offset) {
        keep <- as.character(page[[1L]]) %in% feature_ids
        if (!any(keep)) return(invisible(NULL))
        x <- as.matrix(page[keep, -1L, drop = FALSE])
        storage.mode(x) <- "double"
        rownames(x) <- as.character(page[[1L]])[keep]
        averaged <- integrationAverageRuns(x, key)[, samples, drop = FALSE]
        here <- rowMeans(averaged, na.rm = TRUE)
        here[is.nan(here)] <- NA_real_
        means[match(rownames(averaged), feature_ids)] <<- here
        invisible(NULL)
    })
    means
}

#' KIT-433: map a ranked table's features to the reference organism's STRING identifiers (the reference organism route).
#' Each feature's reference accession (`reference_accession_used`, KIT-167) goes to the STRING identifier(s) the shipped
#' cross-reference table lists for it (all of them with the reference's species prefix, not the first only). Classes of
#' a ranked feature, each once: `mapped` (one STRING identifier), `unmapped` (no reference accession, or an accession
#' with no STRING identifier), `ambiguous` (`map_status` `ambiguous_group` or `ambiguous_gene`, or several STRING
#' identifiers for the accession; left out of the list and the background, counted), `duplicated` (several features
#' on one STRING identifier: the one with the highest mean is kept, the first in input order on a tie, a missing mean
#' last; VAL-1010), `missing_value`. This mapper never changes `integrationEnrichmentMapIdentifiers()`'s rule.
#' @param ranked Data frame with `feature_id` and numeric `value`.
#' @param features The data set's feature table (`feature_id`, `reference_accession_used`, `map_status`).
#' @param reference `integrationEnrichmentReferenceOrganism()`'s list.
#' @param means `integrationEnrichmentFeatureMeans()`'s value for the ranked features.
#' @return As `integrationEnrichmentMapIdentifiers()`: `list(table, mapping, counts, rule)`, plus `reference`
#'   (the reference organism and the SHA-256 of the mapping columns read). `mapping` has `reference_accession` and
#'   `mean_value` columns beside the usual ones; `counts` gain `ambiguous`. Fewer than 10 mapped is refused
#'   (`integration_enrichment_too_few_mapped`).
#' @noRd
integrationEnrichmentMapReference <- function(ranked, features, reference, means) {
    if (!is.data.frame(ranked) || !all(c("feature_id", "value") %in% names(ranked)) || !is.numeric(ranked$value)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
            "the ranked table needs a feature_id column and a numeric value column")
    }
    feature_id <- as.character(ranked$feature_id)
    if (anyNA(feature_id) || anyDuplicated(feature_id)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", "feature ids must be present and unique")
    }
    features <- as.data.frame(features)
    at <- match(feature_id, as.character(features$feature_id))
    accession <- as.character(features$reference_accession_used)[at]
    map_status <- as.character(features$map_status)[at]
    xref <- readReferenceCrossReferenceTable(reference$xref)
    entries <- referenceXrefEntries(xref[["STRING"]], paste0(reference$string_species, "."))
    in_xref <- match(accession, xref[["Entry"]])
    n_ids <- ifelse(is.na(in_xref), 0L, lengths(entries)[in_xref])
    first_id <- vapply(seq_along(feature_id), function(i) if (n_ids[[i]] == 1L) entries[[in_xref[[i]]]][[1L]] else
        NA_character_, character(1))
    value <- as.numeric(ranked$value)
    ambiguous <- map_status %in% c("ambiguous_group", "ambiguous_gene") | n_ids > 1L
    status <- ifelse(is.na(value), "missing_value", ifelse(ambiguous, "ambiguous", ifelse(is.na(accession) | n_ids == 0L,
        "unmapped", "mapped")))
    mean_value <- as.numeric(means[match(feature_id, names(means))])
    candidate <- which(status == "mapped")
    keep_order <- candidate[order(-mean_value[candidate], candidate, na.last = TRUE)]
    status[keep_order[duplicated(first_id[keep_order])]] <- "duplicated"
    identifier <- ifelse(status %in% c("mapped", "duplicated"), first_id, NA_character_)
    mapping <- data.frame(feature_id = feature_id, identifier = identifier, value = value, status = status,
        reference_accession = accession, mean_value = mean_value, stringsAsFactors = FALSE)
    kept <- status == "mapped"
    table <- data.frame(identifier = identifier[kept], value = value[kept], feature_id = feature_id[kept],
        stringsAsFactors = FALSE)
    counts <- list(features = length(feature_id), mapped = sum(kept), unmapped = sum(status == "unmapped"),
        duplicated = sum(status == "duplicated"), missing_value = sum(status == "missing_value"),
        ambiguous = sum(status == "ambiguous"))
    rule <- list(omic = NA_character_, id_type = "reference", id_column = INTEGRATION_ENRICHMENT_REFERENCE_COLUMN,
        duplicates = INTEGRATION_ENRICHMENT_REFERENCE_DUPLICATES, minimum_mapped = INTEGRATION_ENRICHMENT_MIN_MAPPED,
        reference = reference$upid, string_species = reference$string_species, floor = INTEGRATION_ENRICHMENT_REFERENCE_FLOOR)
    # The mapping columns the route read, in a canonical order, as the one checksum that links the result to the mapping.
    read <- data.frame(feature_id = feature_id, reference_accession_used = accession, map_status = map_status,
        stringsAsFactors = FALSE)
    read <- read[order(read$feature_id, method = "radix"), , drop = FALSE]
    rownames(read) <- NULL
    # VAL-1206 APP-06: named for what it covers (the mapping columns this data set's route read), not `mapping_sha256`, which
    # is the reference mapping record's own checksum. Records made before carry the old name (`integrationReferenceColumnsSha`).
    reference$mapping_columns_sha256 <- digest::digest(read, algo = "sha256", serializeVersion = 2L)
    # VAL-1206 APP-11: the two causes of "no match", counted apart (a feature with no reference partner; a feature whose partner
    # has no STRING identifier). Counts only: the classes above are unchanged.
    reference$no_partner <- sum(status == "unmapped" & is.na(accession))
    reference$no_string_id <- sum(status == "unmapped" & !is.na(accession))
    if (counts$mapped < INTEGRATION_ENRICHMENT_MIN_MAPPED) {
        integrationEnrichmentRefuse("integration_enrichment_too_few_mapped",
            sprintf("%d of %d features have an identifier in the right form", counts$mapped, counts$features), counts = counts, rule = rule)
    }
    list(table = table, mapping = mapping, counts = counts, rule = rule, reference = reference)
}

#' KIT-433: the ranked list of a ranking mapped by the reference organism route. The one function both the STRING
#' request (`runIntegrationEnrichment`) and the declared kernel call, so that the identifiers asked for and the
#' identifiers the kernel checks come from the same mapping and the same means (VAL-1010).
#' @param ranking The ranking product.
#' @param p The resolved settings (`view`, `string_species`).
#' @param object The inputs state (`features`, `design_matrix`, `inputs`).
#' @param manager,source The integration owner and the inputs state's reference.
#' @param model_value,model_parameters The model product and its resolved parameters.
#' @param pages As `integrationEnrichmentFeatureMeans()`.
#' @return `integrationEnrichmentMapReference()`'s value.
#' @noRd
integrationEnrichmentReferenceMappedList <- function(ranking, p, object, manager, source, model_value, model_parameters,
    pages = integrationStateViewPages(manager, source)) {
    features <- as.data.frame(object@features[[p$view]])
    reference <- integrationEnrichmentReferenceOrganism(features, p$string_species)
    r <- ranking$ranking[ranking$ranking$status == "ranked", , drop = FALSE]
    ranked <- data.frame(feature_id = r$feature_id, value = r$correlation, stringsAsFactors = FALSE)
    means <- integrationEnrichmentFeatureMeans(object, manager, source, model_value, model_parameters, p$view,
        ranked$feature_id, pages = pages)
    mapped <- integrationEnrichmentMapReference(ranked, features, reference, means)
    mapped$rule$omic <- p$omic
    mapped
}

#' KIT-433: what the product keeps of the reference organism route: the reference, the checksums that link the result
#' to the mapping and to the cross-reference table, the counts by class, and whether the resolved share is below the
#' floor. Resolved = mapped + duplicated (features resolved to exactly one STRING identifier); ambiguous count as not
#' resolved.
#' @param mapped `integrationEnrichmentMapReference()`'s value.
#' @noRd
integrationEnrichmentReferenceRoute <- function(mapped) {
    reference <- mapped$reference
    counts <- mapped$counts
    resolved <- counts$mapped + counts$duplicated
    share <- if (counts$features > 0L) resolved / counts$features else NA_real_
    list(upid = reference$upid, name = reference$name, release = reference$release,
        string_species = reference$string_species, xref_sha256 = reference$xref_sha256,
        mapping_columns_sha256 = reference$mapping_columns_sha256, identity_sha256 = reference$identity_sha256,
        no_partner = reference$no_partner, no_string_id = reference$no_string_id,
        coverage = reference$coverage, evalue = reference$evalue, min_identity = reference$min_identity,
        features = counts$features, resolved = resolved,
        mapped = counts$mapped, duplicated = counts$duplicated, ambiguous = counts$ambiguous, unmapped = counts$unmapped,
        missing_value = counts$missing_value, share = share, floor = INTEGRATION_ENRICHMENT_REFERENCE_FLOOR,
        below_floor = isTRUE(share < INTEGRATION_ENRICHMENT_REFERENCE_FLOOR), duplicates = INTEGRATION_ENRICHMENT_REFERENCE_DUPLICATES)
}

# --- KIT-183: the correlation-adjusted test of record (VAL-51, VAL-53) ---

#' The biological samples of a data set (KIT-183 5.1 step 1, S_d): the model's biological samples that have at least
#' one run in the data set, after the model's sample match, in the model's order.
#' @param object The inputs state (`design_matrix`, `inputs`; the data sets' column names).
#' @param value The model product; `model_parameters` its resolved parameters (the sample match).
#' @param view The data set.
#' @return Character vector of biological samples.
#' @noRd
integrationEnrichmentViewSamples <- function(object, value, model_parameters, view) {
    design <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    rows <- design[design$omic == integrationViewOmics(object)[[view]], , drop = FALSE]
    key <- rows$biological_sample[match(names(object@views[[view]])[-1L], rows$run)]
    samples <- as.character(value$factors$biological_sample)
    samples[samples %in% key]
}

#' The design of the correlated tests (KIT-183 5.1 step 5, 8.8): the columns `intercept` and `factor` over S_d, then
#' one column per covariate, named by the caller (KIT-184 adds RUV's removed factors through this argument). With
#' `covariates = NULL` the design is exactly [1, f]. Every call takes the factor's column by its name, so added columns
#' never move the tested coefficient.
#' @param f The oriented factor scores over S_d.
#' @param covariates NULL, or a numeric matrix or data frame with one row per sample of S_d in S_d's order (aligned by
#'   `integrationEnrichmentTestValues()`), named columns other than `intercept` and `factor`, no missing value.
#' @return The design matrix. A design whose rank is below its number of columns is refused
#'   (`integration_enrichment_parameters_invalid`).
#' @noRd
integrationEnrichmentTestDesign <- function(f, covariates = NULL) {
    invalid <- function() integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
        "the covariates of the test's design are not valid")
    f <- as.numeric(f)
    design <- cbind(intercept = 1, factor = f)
    if (!is.null(covariates)) {
        w <- as.matrix(covariates)
        names <- colnames(w)
        if (!is.numeric(w) || nrow(w) != length(f) || anyNA(w) || is.null(names) || any(!nzchar(names)) ||
            anyDuplicated(names) || any(names %in% c("intercept", "factor"))) {
            invalid()
        }
        design <- cbind(design, w)
    }
    if (anyNA(design)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", "the factor has a missing value")
    }
    if (qr(design)$rank < ncol(design)) {
        if (is.null(covariates)) {
            integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
                "the factor does not vary over the biological samples")
        }
        invalid()
    }
    design
}

#' The values the correlated tests read (KIT-183 5.1 steps 1 to 5): the data set's values in the inputs state's slot
#' `views` (the normalised values before RUV, the slot the ranking reads), read in row pages as the ranking reads them
#' (only the rows of the ranked, mapped features kept), the runs of each biological sample averaged
#' (`integrationAverageRuns`), on S_d; the features with a value in every sample of S_d (no imputation); among the
#' complete features on one identifier, the one with the largest mean value over S_d (the first in the data set's order
#' on a tie; blind to the test's statistic, VAL-53 (3)); the design [1, f] (`integrationEnrichmentTestDesign`).
#' @param object The inputs state (`features`, `design_matrix`, `inputs`).
#' @param manager,source The integration owner and the inputs state's reference.
#' @param value,model_parameters The model product and its resolved parameters.
#' @param ranking The ranking product (factor, direction, smallest number of samples).
#' @param mapped `integrationEnrichmentMappedList()`'s value (the ranked features and their identifiers).
#' @param view The data set.
#' @param pages `function(view, columns, kernel)` (`integrationStateViewPages()`'s form; tests may pass another).
#' @param covariates NULL, or (KIT-184: the removed RUV factors, `integrationEnrichmentRemovedFactors()$covariates`) a
#'   numeric matrix or data frame whose row names are biological samples (a superset of S_d allowed), aligned here to
#'   S_d; a sample of S_d without a row is refused. With q covariates the data set needs max(4, `min_samples`) + q
#'   biological samples (KIT-184 5.1 step 3: one sample counted off per covariate; equal to KIT-183's floor at q = 0),
#'   and a factor that is a combination of an intercept and the covariates (R-squared of at least 1 - 1e-8) is refused
#'   (`integration_enrichment_factor_collinear`).
#' @return `list(y, f, design, samples, feature_id, counts, design_columns, design_covariates)`: `y` the identifiers of
#'   U_cam (rows, named by identifier, in the data set's order) by S_d; `feature_id` the feature kept per identifier;
#'   `counts` `samples`, `mapped`, `complete`, `incomplete`, `collapsed`, `universe`. With covariates only (KIT-184):
#'   `run_complete`, the features of U_cam with a value in every run of the data set, and `factor_r2`, the share of the
#'   factor's variance over S_d that the covariates explain. Refused below the sample floor
#'   (`integration_enrichment_too_few_samples_for_test`) or with fewer than 10 identifiers
#'   (`integration_enrichment_too_few_complete`).
#' @noRd
integrationEnrichmentTestValues <- function(object, manager, source, value, model_parameters, ranking, mapped, view,
    pages = integrationStateViewPages(manager, source), covariates = NULL) {
    samples <- integrationEnrichmentViewSamples(object, value, model_parameters, view)
    n <- length(samples)
    # KIT-184 (5.1 step 3): one sample is counted off per covariate; what is left must meet KIT-183's floor.
    removed <- if (is.null(covariates)) 0L else NCOL(covariates)
    needed <- max(4L, as.integer(ranking$min_samples)) + removed
    if (n < needed) {
        detail <- sprintf("%d biological samples in %s", n, view)
        if (removed > 0L) {
            integrationEnrichmentRefuse("integration_enrichment_too_few_samples_for_test", detail,
                values = list(removed, needed, n), form = "covariates", samples = n, needed = needed)
        }
        integrationEnrichmentRefuse("integration_enrichment_too_few_samples_for_test", detail, values = list(needed),
            samples = n, needed = needed)
    }
    f <- ranking$direction$sign * as.numeric(value$factors[[ranking$factor]])[match(samples,
        as.character(value$factors$biological_sample))]
    factor_r2 <- NULL
    if (!is.null(covariates)) {
        at <- match(samples, rownames(covariates))
        if (is.null(rownames(covariates)) || anyNA(at)) {
            integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
                "the covariates of the test's design are not valid")
        }
        covariates <- covariates[at, , drop = FALSE]
        # KIT-184 (5.5): the share of the factor's variance the covariates explain; an exact combination is refused.
        factor_r2 <- 0
        total <- sum((f - mean(f))^2)
        if (removed > 0L && is.numeric(as.matrix(covariates)) && !anyNA(covariates) && isTRUE(total > 0)) {
            factor_r2 <- 1 - sum(stats::lm.fit(cbind(1, as.matrix(covariates)), f)$residuals^2) / total
            if (factor_r2 >= 1 - 1e-8) {
                integrationEnrichmentRefuse("integration_enrichment_factor_collinear", values = list(view),
                    factor_r2 = factor_r2)
            }
        }
    }
    design <- integrationEnrichmentTestDesign(f, if (removed > 0L) covariates)
    m <- mapped$mapping
    candidate <- m$status %in% c("mapped", "duplicated")
    ids <- stats::setNames(as.character(m$identifier[candidate]), as.character(m$feature_id[candidate]))
    runs <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    runs <- runs[runs$omic == integrationViewOmics(object)[[view]], , drop = FALSE]
    columns <- names(object@views[[view]])
    key <- runs$biological_sample[match(columns[-1L], runs$run)]
    parts <- list()
    # KIT-184: per feature, whether it has a value in every run of the data set (counted on the pages read here).
    every_run <- list()
    pages(view, columns, function(page, offset) {
        keep <- as.character(page[[1L]]) %in% names(ids)
        if (!any(keep)) return(invisible(NULL))
        x <- as.matrix(page[keep, -1L, drop = FALSE])
        storage.mode(x) <- "double"
        rownames(x) <- as.character(page[[1L]])[keep]
        parts[[length(parts) + 1L]] <<- integrationAverageRuns(x, key)[, samples, drop = FALSE]
        every_run[[length(every_run) + 1L]] <<- stats::setNames(rowSums(is.na(x)) == 0L, rownames(x))
        invisible(NULL)
    })
    x <- if (length(parts)) do.call(rbind, parts) else matrix(numeric(), 0L, n, dimnames = list(NULL, samples))
    complete <- stats::complete.cases(x)
    x <- x[complete, , drop = FALSE]
    identifier <- unname(ids[rownames(x)])
    means <- rowMeans(x)
    by_identifier <- order(identifier, -means, seq_along(means))
    kept <- sort(by_identifier[!duplicated(identifier[by_identifier])])
    y <- x[kept, , drop = FALSE]
    feature_id <- rownames(y)
    rownames(y) <- identifier[kept]
    counts <- list(samples = n, mapped = length(ids), complete = nrow(x), incomplete = length(ids) - nrow(x),
        collapsed = nrow(x) - length(kept), universe = length(kept))
    if (counts$universe < INTEGRATION_ENRICHMENT_MIN_MAPPED) {
        integrationEnrichmentRefuse("integration_enrichment_too_few_complete",
            sprintf("%d of %d identifiers in the right form measured in all %d biological samples", counts$universe,
                length(unique(ids)), n), counts = counts)
    }
    # KIT-184 states the canonical text of a design with covariates (`integrationResolveEnrichmentCovariates()`).
    out <- list(y = y, f = f, design = design, samples = samples, feature_id = feature_id, counts = counts,
        design_columns = colnames(design), design_covariates = if (is.null(covariates)) "none" else NA_character_)
    if (!is.null(covariates)) {
        out$run_complete <- sum(unlist(every_run)[feature_id])
        out$factor_r2 <- factor_r2
    }
    out
}

#' The correlated tests on one database's sets (KIT-183 5.1 steps 6 and 7; 5.3). `camera`: limma's camera on the
#' values with the design and the factor's column by name, the correlation within each set estimated
#' (`inter.gene.cor = NA`), negative estimates kept (`allow.neg.cor = TRUE`, VAL-53 (2)), moderated variances with an
#' abundance trend, parametric, directional. `camera_pr`: limma's cameraPR on camera's own statistic (the moderated t
#' of the factor's coefficient, `eBayes(lmFit(y, design), trend = TRUE)`, as z-scores by `zscoreT(approx = TRUE,
#' method = "hill")`) with the correlation assumed to be 0.01. An error of limma is refused
#' (`integration_enrichment_method_failed`); no other test is run in its place (INT-19).
#' @param values `integrationEnrichmentTestValues()`'s value.
#' @param term2gene,term2name The sets (restricted to U_cam) and their names.
#' @param settings `min_size`, `max_size` (members of U_cam) and, for the simulation's sensitivity arm of `camera` only,
#'   `allow_neg_cor` (absent: TRUE).
#' @param test `camera`, `camera_pr` or (KIT-191 5.3) `camera_floor`: camera with `allow.neg.cor = FALSE`, the
#'   correlation column the estimate before the floor.
#' @return `list(method, engine, settings, terms, test_counts, design_columns, design_covariates)`; `terms` one row per
#'   tested set: `ID`, `Description`, `setSize`, `Direction`, `correlation`, `effect`, `pvalue`, `p.adjust` (BH over
#'   the sets of the call), `test`.
#' @noRd
integrationEnrichmentCamera <- function(values, term2gene, term2name, settings, test) {
    y <- values$y
    design <- values$design
    coefficient <- which(colnames(design) == "factor")
    # KIT-191 (5.3): the test sets the floor; the internal hook keeps its meaning for `camera` only.
    allow_neg_cor <- if (identical(test, "camera_floor")) FALSE else settings$allow_neg_cor %||% TRUE
    index <- split(as.character(term2gene$gene), as.character(term2gene$term))
    sizes <- lengths(index)
    index <- index[sizes >= settings$min_size & sizes <= settings$max_size]
    engine <- list(limma = as.character(utils::packageVersion("limma")))
    out <- list(method = test, engine = engine,
        settings = list(min_size = settings$min_size, max_size = settings$max_size, allow_neg_cor = allow_neg_cor,
            test_settings = INTEGRATION_ENRICHMENT_TEST_SETTINGS[[test]]),
        test_counts = values$counts, design_columns = colnames(design),
        design_covariates = values$design_covariates %||% "none")
    if (!length(index)) {
        out$terms <- data.frame(ID = character(), Description = character(), setSize = integer(), Direction = character(),
            correlation = numeric(), effect = numeric(), pvalue = numeric(), p.adjust = numeric(), test = character(),
            stringsAsFactors = FALSE)
        return(out)
    }
    outcome <- tryCatch({
        fit <- limma::eBayes(limma::lmFit(y, design), trend = TRUE)
        z <- limma::zscoreT(fit$t[, coefficient], df = fit$df.total, approx = TRUE, method = "hill")
        names(z) <- rownames(y)
        table <- if (test %in% c("camera", "camera_floor")) {
            limma::camera(y, index, design = design, contrast = coefficient, inter.gene.cor = NA,
                allow.neg.cor = allow_neg_cor, use.ranks = FALSE, trend.var = TRUE, sort = FALSE, directional = TRUE)
        } else {
            limma::cameraPR(z, index, use.ranks = FALSE, inter.gene.cor = 0.01, sort = FALSE, directional = TRUE)
        }
        list(z = z, table = table)
    }, error = \(e) e)
    if (inherits(outcome, "error")) {
        integrationEnrichmentRefuse("integration_enrichment_method_failed", conditionMessage(outcome),
            engine_message = conditionMessage(outcome))
    }
    z <- outcome$z
    table <- outcome$table
    # camera's own contrast: the mean of z over the set minus the mean over the other features of U_cam.
    effect <- vapply(index, function(members) {
        inside <- names(z) %in% members
        mean(z[inside]) - mean(z[!inside])
    }, numeric(1))
    names_by_term <- stats::setNames(as.character(term2name$name), as.character(term2name$term))
    description <- unname(names_by_term[names(index)])
    description[is.na(description)] <- names(index)[is.na(description)]
    terms <- data.frame(ID = names(index), Description = description, setSize = as.integer(table$NGenes),
        Direction = as.character(table$Direction),
        correlation = if (test %in% c("camera", "camera_floor")) as.numeric(table$Correlation) else 0.01,
        effect = unname(effect), pvalue = as.numeric(table$PValue), stringsAsFactors = FALSE)
    terms$p.adjust <- stats::p.adjust(terms$pvalue, "BH")
    terms$test <- test
    terms <- terms[order(terms$pvalue, terms$ID, method = "radix"), , drop = FALSE]
    rownames(terms) <- NULL
    out$terms <- terms
    out
}

#' KIT-191 (5.2 step 2): Fisher's z of correlations, clamped to +-(1 - 1e-12) as KIT-183's simulation did.
#' @noRd
integrationEnrichmentFisherZ <- function(r) atanh(pmax(pmin(r, 1 - 1e-12), -1 + 1e-12))

#' KIT-191 (5.2 steps 3 and 4): PCGSE's two-sample t of each set against the other features (variance inflation 1,
#' pooled over in and out, G - 2 degrees of freedom), from the sums and sums of squares in and out of each set, the
#' set's sums taken by indexing its members' rows (the arithmetic of KIT-183's `pcgseT()`, without its dense
#' set-by-feature matrix).
#' @param stat Features x columns (one column per reordering, or one).
#' @param members List of row indices, one element per set.
#' @return `list(t, effect)`: sets x columns; `effect` the mean in the set minus the mean outside.
#' @noRd
integrationEnrichmentSetT <- function(stat, members) {
    stat <- as.matrix(stat)
    g <- nrow(stat)
    squares <- stat^2
    sum_all <- colSums(stat)
    sq_all <- colSums(squares)
    t <- effect <- matrix(NA_real_, length(members), ncol(stat))
    for (i in seq_along(members)) {
        rows <- members[[i]]
        m1 <- length(rows)
        m2 <- g - m1
        sum_in <- colSums(stat[rows, , drop = FALSE])
        sq_in <- colSums(squares[rows, , drop = FALSE])
        mean_a <- sum_in / m1
        mean_b <- (sum_all - sum_in) / m2
        ss_a <- sq_in - m1 * mean_a^2
        ss_b <- (sq_all - sq_in) - m2 * mean_b^2
        pooled <- sqrt((ss_a + ss_b) / (m1 + m2 - 2))
        effect[i, ] <- mean_a - mean_b
        t[i, ] <- effect[i, ] / (pooled * sqrt(1 / m1 + 1 / m2))
    }
    list(t = t, effect = effect)
}

#' KIT-191 (5.6): the permutation test's predicted time in seconds (`INTEGRATION_ENRICHMENT_PERMUTATION_COST`).
#' @param n_samples,features,permutations n_d, G and B.
#' @param members The summed sizes of the sets tested.
#' @param cost The coefficients.
#' @noRd
integrationEnrichmentPermutationSeconds <- function(n_samples, features, permutations, members,
    cost = INTEGRATION_ENRICHMENT_PERMUTATION_COST) {
    cost$a * n_samples * features * permutations + cost$c * features * permutations + cost$s * members * permutations
}

#' KIT-191 (VAL-85 (2), VAL-97; ticket 5.2): the permutation test of PCGSE (Frost et al. 2015) as KIT-183's simulation
#' measured it (`docs/qa/workflow-execution/kit/kit-183/simulate-k183.R`, `comparators()`). Each feature's Pearson
#' correlation with the oriented factor over S_d, Fisher-transformed; each set's uncorrected two-sample t against the
#' other features of U_cam; B free reorderings of the factor's values across the biological samples, drawn once per
#' call with the declared seed and R's default generator kinds (the session's random state is restored), the model
#' unchanged; the same reorderings for every set. p = (1 + b) / (1 + B), b the reorderings whose |t*| is at least |t|
#' less `INTEGRATION_ENRICHMENT_PERMUTATION_TIE` (so exact ties such as the factor's reflection are always counted), a
#' reordering that leaves the factor's values in their own order (the identity, or one among tied values) counted
#' without comparing (Phipson and Smyth 2010); (1 + d) / (1 + B) is then a lower bound of every p-value. Two-sided; `Direction` the sign of t; BH over the sets of the call.
#' Reorderings are processed in blocks of min(B, 1000, floor(5e6 / G)) columns. Refusals as `camera`; a run predicted
#' above `settings$time_limit` seconds is refused (`integration_enrichment_test_too_large`; the tab), without a limit the
#' predicted time is given in a message first (scripts). No other test is run in its place (INT-19).
#' @param values `integrationEnrichmentTestValues()`'s value (`y`, `f`, `counts`; covariates are never used).
#' @param term2gene,term2name The sets (restricted to U_cam) and their names.
#' @param settings `min_size`, `max_size`, `permutations` (absent: 1000), `time_limit` (seconds, or absent).
#' @param seed The declared seed.
#' @return `camera`'s form with `correlation` NA and `test = "permutation"`, plus `permutation`: `seed`,
#'   `permutations`, `identity_draws` (d, the reorderings that left the factor unchanged), `min_p` ((1 + d)/(1 + B)),
#'   `samples`.
#' @noRd
integrationEnrichmentPermutation <- function(values, term2gene, term2name, settings, seed) {
    invalid <- function(detail) integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", detail)
    whole <- function(x, lower) is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x) && x >= lower
    permutations <- settings$permutations %||% INTEGRATION_ENRICHMENT_PERMUTATIONS[[1L]]
    if (!whole(permutations, 1)) invalid("the number of reorderings of the permutation test must be a whole number of 1 or more")
    if (!whole(seed, 0) || seed > .Machine$integer.max) invalid("the seed must be a whole number")
    permutations <- as.integer(permutations)
    seed <- as.integer(seed)
    y <- values$y
    f <- as.numeric(values$f)
    n <- ncol(y)
    g <- nrow(y)
    if (length(f) != n || anyNA(f) || !(stats::var(f) > 0)) invalid("the factor does not vary over the biological samples")
    index <- split(as.character(term2gene$gene), as.character(term2gene$term))
    sizes <- lengths(index)
    index <- index[sizes >= settings$min_size & sizes <= settings$max_size]
    test_settings <- integrationEnrichmentTestSettingsText("permutation", list(seed = seed, permutations = permutations))
    out <- list(method = "permutation", engine = list(R = as.character(getRversion())),
        settings = list(min_size = settings$min_size, max_size = settings$max_size, permutations = permutations, seed = seed,
            test_settings = test_settings),
        test_counts = values$counts, design_covariates = "none")
    if (!length(index)) {
        out$terms <- data.frame(ID = character(), Description = character(), setSize = integer(), Direction = character(),
            correlation = numeric(), effect = numeric(), pvalue = numeric(), p.adjust = numeric(), test = character(),
            stringsAsFactors = FALSE)
        out$permutation <- list(seed = seed, permutations = permutations, identity_draws = NA_integer_, min_p = NA_real_,
            samples = n)
        return(out)
    }
    # The guard (D4 (c)): refused in the tab above its limit; in scripts the predicted time is given first.
    predicted <- integrationEnrichmentPermutationSeconds(n, g, permutations, sum(lengths(index)))
    limit <- settings$time_limit
    if (!is.null(limit) && predicted > limit) {
        integrationEnrichmentRefuse("integration_enrichment_test_too_large",
            values = list(sprintf("%.0f", predicted), g, n, length(index), permutations, as.integer(limit)),
            predicted_seconds = predicted)
    }
    if (is.null(limit)) {
        rlang::inform(sprintf(integrationGuiTexts()[["enrich_test_permutation_time"]], sprintf("%.0f", predicted), g, n,
            length(index), permutations), class = "integration_enrichment_permutation_time")
    }
    members <- lapply(index, function(set) sort(match(set, rownames(y))))
    r <- as.numeric(stats::cor(t(y), f))
    observed <- integrationEnrichmentSetT(integrationEnrichmentFisherZ(r), members)
    t_obs <- observed$t[, 1L]
    perms <- withr::with_seed(seed, vapply(seq_len(permutations), function(i) sample(n), integer(n)),
        .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
    perms <- matrix(perms, n, permutations)
    # Reorderings that leave the factor's values in their own order are counted, never compared (5.2 step 5).
    unchanged <- vapply(seq_len(permutations), function(b) identical(f[perms[, b]], f), logical(1))
    ys <- t(scale(t(y)))
    width <- as.integer(min(permutations, 1000L, max(1L, floor(5e6 / g))))
    exceed <- numeric(length(members))
    for (start in seq.int(1L, permutations, by = width)) {
        columns <- start:min(permutations, start + width - 1L)
        fs <- scale(matrix(f[perms[, columns, drop = FALSE]], n))
        zp <- integrationEnrichmentFisherZ((ys %*% fs) / (n - 1))
        at_least <- abs(integrationEnrichmentSetT(zp, members)$t) >= abs(t_obs) - INTEGRATION_ENRICHMENT_PERMUTATION_TIE
        at_least[, unchanged[columns]] <- TRUE
        exceed <- exceed + rowSums(at_least)
    }
    identity_draws <- sum(unchanged)
    names_by_term <- stats::setNames(as.character(term2name$name), as.character(term2name$term))
    description <- unname(names_by_term[names(index)])
    description[is.na(description)] <- names(index)[is.na(description)]
    terms <- data.frame(ID = names(index), Description = description, setSize = as.integer(lengths(index)),
        Direction = ifelse(t_obs > 0, "Up", "Down"), correlation = NA_real_, effect = observed$effect[, 1L],
        pvalue = (1 + exceed) / (1 + permutations), stringsAsFactors = FALSE)
    terms$p.adjust <- stats::p.adjust(terms$pvalue, "BH")
    terms$test <- "permutation"
    terms <- terms[order(terms$pvalue, terms$ID, method = "radix"), , drop = FALSE]
    rownames(terms) <- NULL
    out$terms <- terms
    out$permutation <- list(seed = seed, permutations = permutations, identity_draws = as.integer(identity_draws),
        min_p = (1 + identity_draws) / (1 + permutations), samples = n)
    out
}

#' The STRING options of the resolved settings.
#' @noRd
integrationEnrichmentStringOptions <- function(p, host = INTEGRATION_STRING_DEFAULT_HOST) {
    integrationStringOptions(ge_fdr = p$string_fdr, rank_direction = p$string_rank_direction, host = host)
}

#' Save a STRING answer in the integration store (KIT-141; audit ENG-07): one table of text, a row per part (the
#' service, the method, the release STRING reported, the request's summary, its submission and status replies as JSON,
#' the results table as STRING sent it). The key is in none of them (`integrationStringRankedEnrichment` removes it).
#' @param context The owner's context, in its state scope.
#' @param response `integrationStringRankedEnrichment()`'s value.
#' @return `list(reference, sha256)`.
#' @noRd
integrationStoreServiceResponse <- function(context, response) {
    json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, null = "null", na = "null"))
    table <- data.frame(part = c("service", "method", "version", "request", "submission", "status", "results_tsv"),
        text = c(response$service, response$method, json(response$version), json(response$request),
            json(response$response$submission), json(response$response$status), response$response$results_tsv),
        stringsAsFactors = FALSE)
    # KIT-357: the identity is that of the whole answer (the table above), whatever the form it is saved in.
    list(reference = saveWorkflowOwnedTable(context, integrationChunkServiceAnswer(table)),
        sha256 = integrationEnrichmentTableSha256(table))
}

#' KIT-357: the most characters of a STRING answer's results one saved row holds. The saved-table codec refuses a row
#' above 64 MiB, and an answer can be larger (a 106 MB one was met); 8 million characters are at most 32 MiB.
#' @noRd
integrationServiceAnswerChunkChars <- function() 8000000L

#' KIT-357: the saved form of an answer's table. An answer whose results text fits in one row is saved as it is. A
#' longer one has its `results_tsv` row replaced by rows `results_tsv.00001`, `results_tsv.00002`, ... holding
#' consecutive pieces of the text, which `integrationServiceResponseFromTable()` joins again without change.
#' @param table The answer's table (`part`, `text`).
#' @noRd
integrationChunkServiceAnswer <- function(table) {
    chunk <- integrationServiceAnswerChunkChars()
    row <- match("results_tsv", table$part)
    text <- table$text[[row]]
    size <- nchar(text, type = "chars")
    if (is.na(size) || size <= chunk) return(table)
    starts <- seq.int(1L, size, by = chunk)
    pieces <- data.frame(part = sprintf("results_tsv.%05d", seq_along(starts)),
        text = substring(text, starts, pmin(starts + chunk - 1L, size)), stringsAsFactors = FALSE)
    rbind(table[-row, , drop = FALSE], pieces)
}

#' The SHA-256 of a saved table's content (its columns, values as text), the identity the enrichment declares.
#' @noRd
integrationEnrichmentTableSha256 <- function(table) {
    digest::digest(lapply(as.list(table), as.character), algo = "sha256")
}

#' A STRING answer read back from its saved table, in `integrationStringRankedEnrichment()`'s form.
#' @param table The saved table (`part`, `text`).
#' @noRd
integrationServiceResponseFromTable <- function(table) {
    text <- stats::setNames(as.character(table$text), as.character(table$part))
    # KIT-357: an answer saved in pieces is joined again, in the order of the pieces' names.
    pieces <- sort(grep("^results_tsv\\.[0-9]{5}$", names(text), value = TRUE), method = "radix")
    if (length(pieces)) text[["results_tsv"]] <- paste0(text[pieces], collapse = "")
    parse <- function(x) jsonlite::fromJSON(x, simplifyVector = FALSE)
    list(service = text[["service"]], method = text[["method"]], version = parse(text[["version"]]),
        request = parse(text[["request"]]), response = list(submission = parse(text[["submission"]]),
            status = parse(text[["status"]]), results_tsv = text[["results_tsv"]]),
        terms = integrationStringTermsTable(text[["results_tsv"]]))
}

#' KIT-429: the identifiers of the organism's downloaded pathway table (KEGG compounds without the "cpd:" prefix; Reactome
#' ChEBI identifiers as "CHEBI:n"), the table against which "found in the pathway table" is counted.
#' @noRd
integrationEnrichmentTableIdentifiers <- function(p, table) {
    if (identical(p$database, "kegg")) {
        organism_links <- grepl(paste0("^path:", p$kegg_organism, "[0-9]{5}$"), table$pathway)
        return(unique(sub("^cpd:", "", table$compound[organism_links])))
    }
    rows <- table[as.character(table$organism) == resolveReactomeOrganism(p$reactome_organism, as.character(table$organism)), ,
        drop = FALSE]
    has <- grepl("[0-9]", as.character(rows$chebi_id))
    unique(paste0("CHEBI:", suppressWarnings(as.integer(regmatches(as.character(rows$chebi_id[has]),
        regexpr("[0-9]+", as.character(rows$chebi_id[has])))))))
}

#' Whether a STRING answer is the answer to this list (KIT-361, A361-07): the SHA-256 of the identifiers as sent, the
#' species, the false discovery rate and the rank direction. The kernel and the background run's replay both ask it.
#' @param response The answer (`integrationStringRankedEnrichment()`'s value).
#' @param ranked The ranked table (`identifier`, `value`).
#' @noRd
integrationStringResponseMatches <- function(response, ranked, species, ge_fdr, rank_direction) {
    request <- response$request
    identical(as.character(request$identifiers_sha256), digest::digest(integrationStringIdentifiersText(ranked),
        algo = "sha256", serialize = FALSE)) && identical(as.character(request$species), as.character(species)) &&
        isTRUE(all.equal(as.numeric(request$ge_fdr), as.numeric(ge_fdr))) &&
        identical(as.integer(request$rank_direction), as.integer(rank_direction))
}

#' The enrichment kernel (KIT-141): the ranked list mapped to the database's identifiers, then for STRING the terms of
#' the saved answer (checked to be the answer to this list and these settings), for KEGG and Reactome the pathway test
#' on the saved tables. Refused when no pathway holds between `min_set_size` and `max_set_size` mapped features
#' (`integration_enrichment_no_testable_set`). The multiple-testing family is one factor, one data set and one database:
#' STRING adjusts within each of its term categories, KEGG and Reactome over every pathway tested (Benjamini-Hochberg);
#' nothing is adjusted across factors, data sets or databases.
#' @param object The inputs state (`features`, `inputs`).
#' @param parameters The declared settings and, beside them, `ranking_value`, `p` (the resolved settings), `response`
#'   (STRING) or `mapping_table` and `mapping_meta` (KEGG, Reactome).
#' @return The enrichment product.
#' @noRd
integrationEnrichmentKernel <- function(object, parameters) {
    p <- parameters$p
    ranking <- parameters$ranking_value
    # KIT-433: the reference organism route's mapping is made by the declaration's kernel (`reference_mapped`), from the
    # same function the STRING request used.
    mapped <- if (identical(p$id_type, "reference")) parameters$reference_mapped else
        integrationEnrichmentMappedList(ranking, p, object@features[[p$view]])
    ranked <- mapped$table[c("identifier", "value")]
    out <- list(schema = INTEGRATION_ENRICHMENT_SCHEMA, factor = p$factor, view = p$view, omic = p$omic, database = p$database,
        settings = p[c("correlation_method", "min_samples", "id_type", "id_column")], direction = ranking$direction,
        ranking_counts = ranking$counts, mapping_counts = mapped$counts, mapping_rule = mapped$rule, mapping = mapped$mapping)
    if (identical(p$id_type, "reference")) out$reference_route <- integrationEnrichmentReferenceRoute(mapped)
    if (identical(p$database, "string")) {
        response <- parameters$response
        request <- response$request
        if (!integrationStringResponseMatches(response, ranked, p$string_species, p$string_fdr, p$string_rank_direction)) {
            integrationEnrichmentRefuse("integration_enrichment_response_mismatch")
        }
        terms <- response$terms
        if (!is.data.frame(terms)) integrationEnrichmentRefuse("integration_enrichment_service_failed", "the results table could not be read")
        rownames(terms) <- NULL
        out$service <- list(name = "STRING", method = response$method, version = response$version, host = request$host,
            species = as.character(request$species), ge_fdr = request$ge_fdr, rank_direction = request$rank_direction,
            identifiers = request$identifiers, identifiers_sha256 = request$identifiers_sha256, queried_at = request$queried_at)
        # KIT-429: an answer saved before the look-up has no counts and its product stays as it was.
        if (!is.null(request$lookup)) out$service$identifier_lookup <- integrationStringLookupCounts(request)
        out$family <- "terms of one STRING category, for one factor and one data set (STRING's Benjamini-Hochberg adjustment)"
        out$tests <- nrow(terms)
        out$terms <- terms
        return(out)
    }
    table <- parameters$mapping_table
    meta <- parameters$mapping_meta
    # KIT-429: the identifiers of valid form that the organism's pathway table holds, and those it does not.
    in_table <- sum(ranked$identifier %in% integrationEnrichmentTableIdentifiers(p, table))
    out$mapping_counts$in_table <- in_table
    out$mapping_counts$not_in_table <- nrow(ranked) - in_table
    settings <- integrationGseaSettings(p_adjust_method = "BH", min_size = p$min_set_size, max_size = p$max_set_size,
        p_cutoff = 1, tie_jitter = 0)
    # KIT-183: a correlated test counts and tests the sets on U_cam (the complete identifiers), never on the ranked list.
    test_name <- p$test %||% "gsea"
    correlated <- test_name %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS
    # KIT-191: the permutation test's number of reorderings and, from the tab, its time limit (never declared).
    if (identical(test_name, "permutation")) {
        settings$permutations <- p$permutations %||% INTEGRATION_ENRICHMENT_PERMUTATIONS[[1L]]
        settings$time_limit <- p$time_limit
    }
    values <- if (correlated) parameters$values
    members <- if (correlated) rownames(values$y) else ranked$identifier
    if (identical(p$database, "kegg")) {
        links <- table[c("pathway", "compound")]
        organism_links <- grepl(paste0("^path:", p$kegg_organism, "[0-9]{5}$"), links$pathway)
        sizes <- table(links$pathway[organism_links & sub("^cpd:", "", links$compound) %in% members])
    } else {
        rows <- table[as.character(table$organism) == resolveReactomeOrganism(p$reactome_organism, as.character(table$organism)), ,
            drop = FALSE]
        chebi <- paste0("CHEBI:", suppressWarnings(as.integer(regmatches(as.character(rows$chebi_id),
            regexpr("[0-9]+", as.character(rows$chebi_id))))))
        has <- grepl("[0-9]", as.character(rows$chebi_id))
        pairs <- unique(data.frame(term = rows$reactome_id[has], gene = chebi, stringsAsFactors = FALSE))
        sizes <- table(pairs$term[pairs$gene %in% members])
    }
    testable <- sum(sizes >= p$min_set_size & sizes <= p$max_set_size)
    if (!testable) {
        integrationEnrichmentRefuse("integration_enrichment_no_testable_set", sprintf("%d pathways hold a mapped feature",
            length(sizes)), pathways_with_mapped = length(sizes))
    }
    test <- if (identical(p$database, "kegg")) {
        integrationKeggEnrichment(ranked, links, unique(table[c("pathway", "name")]), p$kegg_organism, meta$release, p$seed,
            settings, test_name, values)
    } else {
        integrationReactomeEnrichment(ranked, table[c("chebi_id", "reactome_id", "reactome_term", "organism")],
            p$reactome_organism, meta$release, p$seed, settings, test_name, values)
    }
    out$service <- list(name = test$database, release = meta$release, sha256 = meta$sha256, url = meta$url,
        downloaded_at = meta$downloaded_at, organism = test$organism, method = test$method, engine = test$engine,
        seed = test$seed, min_set_size = p$min_set_size, max_set_size = p$max_set_size, p_adjust_method = "BH",
        pathways_testable = testable)
    out$family <- sprintf("pathways of %s tested for one factor and one data set (Benjamini-Hochberg)", test$database)
    out$tests <- nrow(test$terms)
    out$terms <- test$terms
    if (correlated) {
        # KIT-183 (7, 8.8): the test, its settings, the counts, the design; no seed (nothing in camera is random).
        out$schema <- INTEGRATION_ENRICHMENT_CORRELATED_SCHEMA
        out$service$seed <- NULL
        out$service$test_settings <- test$settings$test_settings
        out$test <- test_name
        out$test_counts <- test$test_counts
        out$design_columns <- test$design_columns
        out$design_covariates <- test$design_covariates
        # KIT-184 (7.3): a run with the removed RUV factors keeps what its design was made of; a run without them
        # stores exactly KIT-183's product.
        if (!is.null(p$covariates) && test_name %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) {
            n <- as.integer(values$counts$samples)
            q <- ncol(p$covariates$covariates)
            out$design_detail <- c(p$covariates$detail, list(residual_df = n - 2L - q, n_eq = n - q,
                run_complete = as.integer(values$run_complete), factor_r2 = values$factor_r2))
        }
        # KIT-191: the permutation test keeps its seed, its number of reorderings, the reorderings that left the factor
        # unchanged and the smallest p-value the call could give.
        if (identical(test_name, "permutation")) {
            out$service$seed <- test$settings$seed
            out$permutation <- test$permutation
        }
    }
    out
}

#' The enrichment declaration (KIT-141): product only, on the inputs state. Its identity is the state's, the ranking's
#' entity, the database, the identifier column, the saved answer's or tables' SHA-256 and every setting that changes the
#' result; the ranking, the answer and the tables are the product's dependencies.
#' @noRd
#' KIT-433: with `reference = TRUE` (the reference organism route of STRING) the declaration reads the design and the
#' values too (the highest-mean rule of VAL-1010 is computed in the kernel, from the store) and declares three more
#' names (`id_source`, `reference_xref_sha256`, `duplicates_rule`); without it the declaration is exactly as before, so
#' every existing product keeps its identity.
#' @param reference Whether the declaration is the reference route's.
#' @noRd
integrationEnrichmentOperation <- function(reference = FALSE) {
    newWorkflowOperation(INTEGRATION_ENRICHMENT_OPERATION, "IntegrationViewsData",
        fields = c("features", if (reference) "design_matrix", "inputs"), unit = "whole_matrix", output_class = NULL,
        parameters = c("ranking", "database", "id_column", "service_response", "mapping", "organism", "string_species",
            "string_fdr", "string_rank_direction", "min_set_size", "max_set_size", "seed",
            if (reference) c("id_source", "reference_xref_sha256", "duplicates_rule")),
        product_type = "integration.enrichment", factors = list(product_schema = INTEGRATION_ENRICHMENT_SCHEMA),
        kernel = function(object, parameters, store) {
            if (reference) {
                parameters$reference_mapped <- integrationEnrichmentReferenceMappedList(parameters$ranking_value,
                    parameters$p, object, store$manager, store$source, parameters$model_value, parameters$model_parameters)
            }
            integrationEnrichmentKernel(object, parameters)
        })
}

#' The correlated tests' declaration (KIT-183 section 7): product only, on the inputs state, with the design and the
#' sample match's fields (5.1 steps 1 and 2). Its identity is the state's, the ranking's entity, the database, the
#' identifier column, the tables' SHA-256, the organism, the set sizes, the test, its settings text, the values' slot
#' and the design's covariates (`"none"` in this ticket; KIT-184 states its own). `service_response`, the STRING
#' settings and `seed` are not declared: the correlated tests never run on STRING and nothing in camera is random
#' (KIT-191: the permutation test's seed and number of reorderings enter its identity through `test_settings`). The
#' `integration_enrichment` and ranking declarations are unchanged, so every pre-ranked product keeps its identity.
#' The kernel reads the data set's values through the store (`integrationEnrichmentTestValues`).
#' @noRd
integrationEnrichmentCorrelatedOperation <- function() {
    newWorkflowOperation(INTEGRATION_ENRICHMENT_CORRELATED_OPERATION, "IntegrationViewsData",
        fields = c("features", "design_matrix", "inputs"), unit = "whole_matrix", output_class = NULL,
        parameters = c("ranking", "database", "id_column", "mapping", "organism", "min_set_size", "max_set_size", "test",
            "test_settings", "values_slot", "design_covariates"),
        product_type = "integration.enrichment",
        factors = list(product_schema = INTEGRATION_ENRICHMENT_CORRELATED_SCHEMA),
        kernel = function(object, parameters, store) {
            p <- parameters$p
            mapped <- integrationEnrichmentMappedList(parameters$ranking_value, p, object@features[[p$view]])
            # KIT-184: with the adjustment for removed RUV factors, the covariates and the declared text of the design.
            values <- integrationEnrichmentTestValues(object, store$manager, store$source,
                parameters$model_value, parameters$model_parameters, parameters$ranking_value, mapped, p$view,
                covariates = p$covariates$covariates)
            if (!is.null(p$covariates)) values$design_covariates <- p$design_covariates
            parameters$values <- values
            integrationEnrichmentKernel(object, parameters)
        })
}

#' Run an enrichment of a trained model's factor and accept it on the head (KIT-141). In the app process, in order:
#' the ranking (a declared operation; a saved ranking of the same model and settings is reused); for STRING the query,
#' with the key held only by this call (`query`), unless a saved answer is given (`response`, the replay); the answer or
#' the KEGG/Reactome tables saved as tables of the store; the enrichment (a declared operation, no network); the result
#' kept under the model's entry on the head. The key is never a setting, never in the operations' parameters, their
#' identities, the head or a file.
#' @param manager The integration owner with an accepted model.
#' @param parameters The request (`integrationResolveEnrichmentParameters`).
#' @param api_key The user's STRING key (STRING only; not needed with `response`).
#' @param mapping KEGG and Reactome: the downloaded tables (`integrationDownloadKeggMapping()` or
#'   `integrationDownloadReactomeMapping()`'s value).
#' @param response STRING: a saved answer to use instead of a query (`integrationServiceResponseFromTable()`'s form).
#' @param query The STRING client (`integrationStringRankedEnrichment`).
#' @param host The STRING address queried.
#' @param time_limit KIT-191 (D4 (c)): the longest predicted run of the permutation test accepted, in seconds (the
#'   tab: `INTEGRATION_ENRICHMENT_TAB_SECONDS`); NULL (scripts) runs it after a message giving the predicted time.
#' @return `list(run, ranking, entry)`: the enrichment's run (`status`, `value`, `reference`), the ranking's run and the
#'   entry kept on the head.
#' @noRd
runIntegrationEnrichment <- function(manager, parameters, api_key = NULL, mapping = NULL, response = NULL,
    query = integrationStringRankedEnrichment, host = INTEGRATION_STRING_DEFAULT_HOST, time_limit = NULL) {
    if (!usesWorkflowReferenceStates(manager)) {
        cli::cli_abort("the integration enrichment needs the integration owner", class = "saved_entity_scope")
    }
    withWorkflowStateScope(manager, function() {
        context <- manager$.context
        export <- context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
        if (is.null(export)) integrationEnrichmentRefuse("integration_enrichment_no_model")
        source <- export$source
        value <- hydrateSavedWorkflowEntity(context$store, export$reference)$value
        integrationAssertModelProduct(value)
        object <- readWorkflowExecutionComponents(manager, source, fields = c("features", "design_matrix", "inputs"))
        n_samples <- if (is.character(parameters$view) && length(parameters$view) == 1L &&
            parameters$view %in% names(value$weights)) {
            length(integrationEnrichmentViewSamples(object, value, export$parameters, parameters$view))
        } else {
            NA_integer_
        }
        # KIT-184: the model's parameters decide the default of the adjustment for removed RUV factors.
        p <- integrationResolveEnrichmentParameters(parameters, value, object, n_samples, model_parameters = export$parameters)
        p$time_limit <- time_limit
        if (p$database %in% c("kegg", "reactome") && !(is.list(mapping) && identical(tolower(mapping$database),
            p$database) && is.data.frame(mapping$table))) {
            integrationEnrichmentRefuse("integration_enrichment_parameters_invalid",
                sprintf("download the %s tables first", if (p$database == "kegg") "KEGG" else "Reactome"), form = "no_tables")
        }
        ranking <- withCallingHandlers(runSavedOperation(manager, integrationEnrichmentRankingOperation(), source,
            list(model = export$reference$entity_id, factor = p$factor, view = p$view, correlation_method = p$correlation_method,
                min_samples = p$min_samples, direction_rule = INTEGRATION_ENRICHMENT_DIRECTION_RULE, model_value = value,
                model_parameters = export$parameters), dependencies = list(export$reference)),
            error = function(error) clearWorkflowStepProvenance(manager))
        clearWorkflowStepProvenance(manager)
        stored <- NULL
        extra <- list()
        # KIT-433: the reference organism route of STRING (resolved only for STRING, `id_type` "reference").
        reference_route <- identical(p$id_type, "reference")
        if (identical(p$database, "string")) {
            if (is.null(response)) {
                mapped <- if (reference_route) {
                    integrationEnrichmentReferenceMappedList(ranking$value, p, object, manager, source, value, export$parameters)
                } else {
                    integrationEnrichmentMappedList(ranking$value, p, object@features[[p$view]])
                }
                response <- query(mapped$table[c("identifier", "value")], api_key, p$string_species,
                    integrationEnrichmentStringOptions(p, host))
                api_key <- NULL
                recordWorkflowExternalResource(manager, "string-db", response$version$string_version %||% NA_character_,
                    "database_version", query_summary = sprintf("values/ranks enrichment, %s, %s, species %s, %d identifiers",
                        p$factor, p$view, p$string_species, as.integer(response$request$identifiers)))
                # KIT-429 (I429-04): the name look-up is a second request to the same service, recorded beside the first.
                lookup <- integrationStringLookupCounts(response$request)
                recordWorkflowExternalResource(manager, "string-db", response$version$string_version %||% NA_character_,
                    "database_version", query_summary = sprintf("name look-up, %s, %s, species %s, %s identifiers in %d requests (%s)",
                        p$factor, p$view, p$string_species, if (is.na(lookup$sent)) "an unknown number of" else as.character(lookup$sent),
                        as.integer(ceiling(as.integer(response$request$identifiers) / INTEGRATION_STRING_LOOKUP_CHUNK)),
                        gsub("_", " ", lookup$state)))
            }
            stored <- integrationStoreServiceResponse(context, response)
            extra <- list(response = response)
            if (reference_route) extra <- c(extra, list(model_value = value, model_parameters = export$parameters))
            organism <- as.character(p$string_species)
        } else {
            table <- as.data.frame(mapping$table, stringsAsFactors = FALSE)
            stored <- list(reference = saveWorkflowOwnedTable(context, table), sha256 = integrationEnrichmentTableSha256(table))
            meta <- mapping[c("database", "release", "sha256", "url", "downloaded_at")]
            extra <- list(mapping_table = table, mapping_meta = meta)
            organism <- if (p$database == "kegg") p$kegg_organism else p$reactome_organism
        }
        correlated <- p$database != "string" && p$test %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS
        if (correlated) {
            # KIT-183: the correlated tests' own declaration (section 7); the pre-ranked test's is unchanged.
            declared <- list(ranking = ranking$reference$entity_id, database = p$database, id_column = p$id_column,
                mapping = stored$sha256, organism = organism, min_set_size = p$min_set_size, max_set_size = p$max_set_size,
                test = p$test, test_settings = integrationEnrichmentTestSettingsText(p$test, p), values_slot = "views",
                # KIT-184 (7.3): "none", or the canonical text naming the removed factors' file; the setting itself is
                # not declared, so a run without the adjustment keeps KIT-183's identity on either model.
                design_covariates = p$design_covariates %||% "none")
            operation <- integrationEnrichmentCorrelatedOperation()
            extra <- c(extra, list(model_value = value, model_parameters = export$parameters))
        } else {
            declared <- list(ranking = ranking$reference$entity_id, database = p$database, id_column = p$id_column,
                service_response = if (p$database == "string") stored$sha256 else "none",
                mapping = if (p$database == "string") "none" else stored$sha256, organism = organism,
                string_species = p$string_species, string_fdr = p$string_fdr, string_rank_direction = p$string_rank_direction,
                min_set_size = p$min_set_size, max_set_size = p$max_set_size, seed = p$seed)
            if (reference_route) {
                # KIT-433: declared on this route only (the `referenceEnrichmentNames` pattern of KIT-167).
                declared <- c(declared, list(id_source = "reference_mapping",
                    reference_xref_sha256 = integrationEnrichmentReferenceOrganism(object@features[[p$view]],
                        p$string_species)$xref_sha256, duplicates_rule = INTEGRATION_ENRICHMENT_REFERENCE_DUPLICATES))
            }
            operation <- integrationEnrichmentOperation(reference = reference_route)
        }
        run <- withCallingHandlers(runSavedOperation(manager, operation, source,
            c(declared, list(p = p, ranking_value = ranking$value), extra),
            dependencies = list(ranking$reference, stored$reference)), error = function(error) clearWorkflowStepProvenance(manager))
        clearWorkflowStepProvenance(manager)
        entry <- acceptIntegrationEnrichment(manager, export, run, ranking, p, stored, extra$mapping_meta,
            strength = if (p$database != "string") integrationEnrichmentFactorStrength(value, p$factor, p$view))
        list(run = run, ranking = ranking, entry = entry)
    })
}

#' The head's key of one enrichment: factor, data set and database; KIT-183: and the test for a correlated test
#' (`factor|view|database|camera`), so that both tests' results can be kept side by side. The pre-ranked test and
#' STRING keep the key without a suffix. KIT-184 (7.3; VAL-62, VAL-160): for a test that has a design, the form with
#' the adjustment for removed RUV factors gains `|adjusted`, whatever the model was trained on, so the two forms are
#' kept side by side; the form without it, which is the default and what an entry stored before KIT-184 is, has no
#' suffix; the permutation and the pre-ranked test never have one.
#' @param adjust The entry's resolved `adjust_ruv_factors`, or NULL (an entry stored before KIT-184: no suffix).
#' @noRd
integrationEnrichmentKey <- function(factor, view, database, test = NULL, adjust = NULL) {
    key <- paste(factor, view, database, sep = "|")
    if (!identical(database, "string") && isTRUE(test %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS)) {
        key <- paste(key, test, sep = "|")
        if (isTRUE(test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) && isTRUE(adjust)) {
            key <- paste(key, "adjusted", sep = "|")
        }
    }
    key
}

#' A factor's variance explained in a data set, and the largest of any factor there (KIT-183 5.5,
#' `enrich_factor_strength`): the model product's `variance_explained` (`r2_percent`, the variance of the data set's
#' selected, scaled features, INT-12).
#' @param value The model product.
#' @param factor,view The factor and data set.
#' @return `list(factor_r2_percent, largest_r2_percent)`, or NULL when the table lacks them.
#' @noRd
integrationEnrichmentFactorStrength <- function(value, factor, view) {
    v <- value$variance_explained
    if (!is.data.frame(v) || !all(c("factor", "view", "r2_percent") %in% names(v))) return(NULL)
    rows <- v[as.character(v$view) == view, , drop = FALSE]
    own <- as.numeric(rows$r2_percent[as.character(rows$factor) == factor])
    if (length(own) != 1L || is.na(own)) return(NULL)
    list(factor_r2_percent = own, largest_r2_percent = max(as.numeric(rows$r2_percent), na.rm = TRUE))
}

#' Keep an enrichment under the model's entry of the head (KIT-141): its product's and ranking's references, the saved
#' answer's or tables' reference and SHA-256, and the settings, as plain values (a reopened store refuses data frames
#' among the head's roots). A later enrichment of the same factor, data set and database replaces it; a new model
#' starts without any (`acceptIntegrationModel` keeps them only for the same model).
#' @return The entry.
#' @noRd
acceptIntegrationEnrichment <- function(manager, export, run, ranking, p, stored, mapping_meta = NULL, strength = NULL) {
    context <- manager$.context
    snapshot <- context$snapshot
    current <- snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    if (!identical(current$reference$entity_id, export$reference$entity_id)) return(invisible(NULL))
    for (reference in list(run$reference, ranking$reference)) {
        if (is.null(snapshot$products[[reference$entity_id]])) rootWorkflowProduct(manager, reference, list(export$source))
    }
    snapshot <- context$snapshot
    current <- snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    settings <- p[c("factor", "view", "omic", "database", "id_type", "id_column", "correlation_method", "min_samples",
        "string_species", "string_fdr", "string_rank_direction", "kegg_organism", "reactome_organism", "min_set_size",
        "max_set_size", "seed", "test", "test_ignored")]
    # KIT-191: a permutation entry keeps its number of reorderings (with its seed, above), so it replays identically.
    if (identical(p$test, "permutation")) settings$permutations <- p$permutations
    # KIT-184 (VAL-62): an entry of a test that has a design keeps the resolved adjustment, so it replays in its form.
    if (is.logical(p$adjust_ruv_factors)) settings$adjust_ruv_factors <- p$adjust_ruv_factors
    entry <- list(factor = p$factor, view = p$view, database = p$database, reference = run$reference,
        ranking = ranking$reference, stored = list(reference = stored$reference, sha256 = stored$sha256,
            kind = if (p$database == "string") "service_response" else "mapping"),
        mapping = if (!is.null(mapping_meta)) lapply(mapping_meta, as.character), settings = settings,
        saved_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
    # KIT-183: the factor's strength in this data set (KEGG and Reactome), and the values the model was trained on.
    entry$factor_r2_percent <- strength$factor_r2_percent
    entry$largest_r2_percent <- strength$largest_r2_percent
    entry$input_matrix <- as.character(export$parameters$input_matrix %||% "uncorrected")
    head_key <- integrationEnrichmentKey(p$factor, p$view, p$database, p$test, p$adjust_ruv_factors)
    current$enrichment[[head_key]] <- entry
    snapshot$exports[[INTEGRATION_MODEL_OPERATION]] <- current
    publishWorkflowStateHead(context, snapshot)
    invisible(entry)
}

#' The enrichment results kept for the latest model, read from the store (KIT-141): per entry its product, ranking and
#' saved answer or tables. Read before the store is closed (the replay).
#' @param manager The integration owner.
#' @return Named list by entry key of `list(entry, value, ranking, stored)`; empty when none.
#' @noRd
integrationRecordedEnrichment <- function(manager) {
    entries <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$enrichment
    if (!length(entries)) return(list())
    withWorkflowStateScope(manager, function() {
        store <- manager$.context$store
        lapply(entries, function(entry) list(entry = entry, value = hydrateSavedWorkflowEntity(store, entry$reference)$value,
            ranking = hydrateSavedWorkflowEntity(store, entry$ranking)$value,
            stored = materializeWorkflowTable(manager$.context, entry$stored$reference)))
    })
}

# --- KEGG and Reactome tables, downloaded in the app (INT-19; audit ENG-26) ---

#' One download (KIT-141): GET with a user agent, a time limit and retries of a busy service; any failure is a classed
#' refusal (`integration_enrichment_download_failed`).
#' @param url The address.
#' @param timeout_seconds The time allowed.
#' @return The body as raw bytes.
#' @noRd
integrationEnrichmentDownload <- function(url, timeout_seconds = 300) {
    requireOptionalPackage("httr2", "the pathway tables' download")
    on.exit(integrationForgetHttpRequest(), add = TRUE)
    request <- httr2::request(url) |>
        httr2::req_user_agent("MultiScholaR") |>
        httr2::req_timeout(timeout_seconds) |>
        httr2::req_retry(max_tries = 3L) |>
        httr2::req_error(is_error = \(response) FALSE)
    response <- tryCatch(httr2::req_perform(request), error = \(e) NULL)
    if (is.null(response)) integrationEnrichmentRefuse("integration_enrichment_download_failed", url)
    status <- httr2::resp_status(response)
    if (status >= 400L) integrationEnrichmentRefuse("integration_enrichment_download_failed", sprintf("%s: HTTP status %d", url, status))
    httr2::resp_body_raw(response)
}

#' Reactome's ChEBI-to-pathway table (KIT-141; ENG-26): the release is read before and after the file, and a release
#' that changed in between is refused (`integration_enrichment_release_changed`), so the file is labelled with the
#' release it came from.
#' @param download `integrationEnrichmentDownload` (tests pass a stand-in).
#' @return `list(database, release, sha256, url, downloaded_at, table)`: `table` with `chebi_id`, `reactome_id`,
#'   `reactome_term`, `organism`; `sha256` of the file's bytes.
#' @noRd
integrationDownloadReactomeMapping <- function(download = integrationEnrichmentDownload) {
    version_url <- "https://reactome.org/ContentService/data/database/version"
    url <- "https://reactome.org/download/current/ChEBI2Reactome_All_Levels.txt"
    release <- function() trimws(rawToChar(download(version_url)))
    before <- release()
    bytes <- download(url)
    after <- release()
    if (!identical(before, after) || !grepl("^[0-9]+$", before)) {
        integrationEnrichmentRefuse("integration_enrichment_release_changed", sprintf("Reactome %s, then %s", before, after))
    }
    table <- utils::read.delim(text = rawToChar(bytes), header = FALSE, sep = "\t", quote = "", comment.char = "",
        stringsAsFactors = FALSE, colClasses = "character")
    if (ncol(table) < 6L) integrationEnrichmentRefuse("integration_enrichment_download_failed", "the Reactome file has another layout")
    table <- data.frame(chebi_id = table[[1L]], reactome_id = table[[2L]], reactome_term = table[[4L]], organism = table[[6L]],
        stringsAsFactors = FALSE)
    list(database = "Reactome", release = paste("Reactome", before), sha256 = digest::digest(bytes, algo = "sha256",
        serialize = FALSE), url = url, downloaded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), table = table)
}

#' KEGG's release marker from the reply of `info/kegg` (KIT-352). The old reply held a line `Release 116.0+/11-21, Nov
#' 25`, kept first when present. KEGG's reply now has no such line: it is tab-separated, one line per database
#' (`pathway<TAB>588<TAB>2026/12/04`). The two databases the tables are made from, pathway and compound, give the
#' marker, labelled so that it reads in the Methods and the report (DRAFT wording for the owner, no comma inside it):
#' `(pathway database: 588 entries as of 2026/12/04; compound database: 19710 entries as of 2026/12/09)`. The other lines
#' (genes, for one) change daily and are left out.
#' @param text The reply of `https://rest.kegg.jp/info/kegg`.
#' @return One string, or `NA_character_` when the reply has neither form.
#' @noRd
integrationKeggReleaseMarker <- function(text) {
    hit <- regmatches(text, regexpr("Release [^,\r\n]+", text))
    if (length(hit)) return(trimws(hit))
    rows <- strsplit(strsplit(text, "\r?\n")[[1L]], "[ \t]+")
    part <- vapply(c("pathway", "compound"), function(name) {
        row <- Find(function(x) {
            x <- x[nzchar(x)]
            length(x) == 3L && identical(x[1L], name) && grepl("^[0-9][0-9,]*$", x[2L]) && grepl("^[0-9]{4}/[0-9]{2}/[0-9]{2}$", x[3L])
        }, rows)
        if (is.null(row)) NA_character_ else sprintf("%s database: %s entries as of %s", name, gsub(",", "", row[nzchar(row)][2L]), row[nzchar(row)][3L])
    }, character(1))
    if (anyNA(part)) NA_character_ else paste0("(", paste(part, collapse = "; "), ")")
}

#' KEGG's compound-to-pathway table for an organism (KIT-141; ENG-26): the release (`info/kegg`) read before and after,
#' the reference pathways' compounds (`link/compound/pathway`) kept for the pathways the organism has
#' (`list/pathway/<organism>`), named as KEGG names them for the organism. KEGG's REST service is free for academic use
#' only (the tab says so before the download).
#' @param organism KEGG organism code.
#' @param download `integrationEnrichmentDownload` (tests pass a stand-in).
#' @return `list(database, release, sha256, url, downloaded_at, table)`: `table` with `pathway` (`path:<organism><5
#'   digits>`), `compound` (`cpd:C.....`), `name`; `sha256` of the two tables' bytes.
#' @noRd
integrationDownloadKeggMapping <- function(organism, download = integrationEnrichmentDownload) {
    if (!is.character(organism) || length(organism) != 1L || !grepl("^[a-z]{3,4}$", organism)) {
        integrationEnrichmentRefuse("integration_enrichment_parameters_invalid", "the KEGG organism must be a KEGG organism code, such as hsa")
    }
    release <- function() {
        text <- rawToChar(download("https://rest.kegg.jp/info/kegg"))
        marker <- integrationKeggReleaseMarker(text)
        if (is.na(marker)) {
            integrationEnrichmentRefuse("integration_enrichment_release_unreadable", substr(gsub("[\r\n\t]+", " ", text), 1L, 120L))
        }
        marker
    }
    lines <- function(bytes) {
        x <- strsplit(rawToChar(bytes), "\n", fixed = TRUE)[[1L]]
        x <- x[nzchar(trimws(x))]
        do.call(rbind, lapply(strsplit(x, "\t", fixed = TRUE), function(row) row[1:2]))
    }
    before <- release()
    link_url <- "https://rest.kegg.jp/link/compound/pathway"
    list_url <- paste0("https://rest.kegg.jp/list/pathway/", organism)
    link_bytes <- download(link_url)
    list_bytes <- download(list_url)
    after <- release()
    if (!identical(before, after)) {
        integrationEnrichmentRefuse("integration_enrichment_release_changed", sprintf("KEGG %s, then %s", before, after))
    }
    links <- lines(link_bytes)
    pathway_col <- if (all(startsWith(links[, 1L], "path:"))) 1L else 2L
    pathway <- links[, pathway_col]
    compound <- links[, 3L - pathway_col]
    named <- lines(list_bytes)
    number <- function(id) sub("^.*([0-9]{5})$", "\\1", id)
    names_by_number <- stats::setNames(named[, 2L], number(named[, 1L]))
    keep <- number(pathway) %in% names(names_by_number) & startsWith(compound, "cpd:")
    table <- data.frame(pathway = paste0("path:", organism, number(pathway[keep])), compound = compound[keep],
        name = unname(names_by_number[number(pathway[keep])]), stringsAsFactors = FALSE)
    table <- unique(table)
    rownames(table) <- NULL
    list(database = "KEGG", release = paste("KEGG", before), sha256 = digest::digest(c(link_bytes, list_bytes), algo = "sha256",
        serialize = FALSE), url = paste(link_url, list_url), downloaded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
        table = table)
}

# --- The record (audit ENG-15) ---

# KIT-357 I04 (owner decision D12, 2026-12-14): the STRING columns the record keeps per term. Every other column of the
# answer (the member lists) stays in the project's saved answer, under the recorded SHA-256.
# The names are STRING's own (api/tsv/downloadenrichmentresults; as the KIT-347 freeze run read them from the live answer
# and as Bioconductor STRINGdb lists them): the 14 columns are category, termID, termDescription, genesMapped, genesInSet,
# enrichmentScore, direction, falseDiscoveryRate, method, and the member lists proteinIDs, proteinLabels,
# proteinInputLabels, proteinInputValues, proteinRanks.
INTEGRATION_RECORD_STRING_COLUMNS <- c("category", "termID", "termDescription", "genesMapped", "genesInSet", "enrichmentScore",
    "direction", "falseDiscoveryRate", "method")

#' The STRING terms as the record keeps them (KIT-357 I04): the short columns only, the rows of the category
#' "Publications" left out and counted. The saved answer and the enrichment product keep every row and column.
#' @param terms STRING's terms table.
#' @return `list(rows, terms_returned, terms_by_category, publications_terms, columns_dropped)`.
#' @noRd
integrationRecordStringTerms <- function(terms) {
    terms <- as.data.frame(terms)
    category <- if ("category" %in% names(terms)) as.character(terms$category) else rep(NA_character_, nrow(terms))
    publications <- category %in% "Publications"
    counts <- table(category[!is.na(category)])
    list(rows = terms[!publications, intersect(INTEGRATION_RECORD_STRING_COLUMNS, names(terms)), drop = FALSE],
        terms_returned = nrow(terms), terms_by_category = as.list(stats::setNames(as.integer(counts), names(counts))),
        publications_terms = sum(publications), columns_dropped = setdiff(names(terms), INTEGRATION_RECORD_STRING_COLUMNS),
        answer_bytes = integrationRecordStringTableBytes(terms))
}

#' The size, in bytes, of STRING's results table as tab-separated text: the header, every cell and the separators
#' (the saved answer is this table plus its few small replies). Read from the table, so no stored answer is read.
#' @noRd
integrationRecordStringTableBytes <- function(terms) {
    cells <- sum(vapply(terms, function(x) sum(nchar(as.character(x), type = "bytes")), numeric(1)))
    sum(nchar(names(terms), type = "bytes")) + cells + (nrow(terms) + 1) * ncol(terms)
}

#' The checksum of the identifier columns a reference organism route read (VAL-1206 APP-06): `mapping_columns_sha256` in a
#' record made now, `mapping_sha256` in one made before the rename.
#' @param route An entry's `reference_route` (record or product).
#' @return One string, or NA.
#' @noRd
integrationReferenceColumnsSha <- function(route) {
    s <- integrationRecordScalar
    value <- s(route$mapping_columns_sha256)
    if (is.na(value)) value <- s(route$mapping_sha256)
    as.character(value)
}

#' The "no match" count of a reference organism route as a phrase (VAL-1206 APP-11, DRAFT WORDING (VAL-1206)): the total, and
#' where the route recorded them apart, its two causes. A route recorded before the split gives the total only.
#' @param route An entry's `reference_route` (record or product).
#' @param total_format,split_format Wordings with `%d` for the total; the split one with two more `%d`: no reference partner,
#'   partner without a STRING identifier.
#' @return One string.
#' @noRd
integrationReferenceNoMatchText <- function(route, total_format, split_format) {
    s <- integrationRecordScalar
    unmapped <- as.integer(s(route$unmapped))
    partner <- as.integer(s(route$no_partner))
    string_id <- as.integer(s(route$no_string_id))
    if (is.na(partner) || is.na(string_id)) return(sprintf(total_format, unmapped))
    sprintf(split_format, unmapped, partner, string_id)
}

#' An enrichment entry's number of terms or pathways in its table (VAL-1206 APP-05): `terms_in_table` in a record made now,
#' `tests` in one made before.
#' @noRd
integrationRecordTermsInTable <- function(entry) {
    s <- integrationRecordScalar
    value <- s(entry$terms_in_table)
    if (is.na(value)) value <- s(entry$tests)
    value
}

#' KIT-429: the record's counts cell of an entry: measured, ranked, identifiers in the right form, then what was found
#' in the database (the pathway table for KEGG and Reactome, STRING's name look-up for STRING), or "not recorded" for an
#' entry made before the counts existed.
#' @param entry An entry of the record's enrichment block.
#' @noRd
integrationRecordCountsText <- function(entry, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    base <- sprintf(texts[["enrich_counts_value"]], as.integer(s(entry$ranking_counts$features)),
        as.integer(s(entry$ranking_counts$ranked)), as.integer(s(entry$mapping_counts$mapped)))
    if (identical(s(entry$database), "string")) {
        lookup <- integrationRecordLookup(entry$service)
        route <- entry$reference_route
        reference <- if (!is.null(route)) paste0(sprintf(texts[["enrich_counts_reference"]], as.character(s(route$name)),
            as.integer(s(route$resolved)), as.integer(s(route$features)), as.integer(s(route$ambiguous)),
            integrationReferenceNoMatchText(route, texts[["enrich_counts_no_match"]], texts[["enrich_counts_no_match_split"]]),
            as.integer(s(route$duplicated))),
            if (isTRUE(as.logical(s(route$below_floor)))) sprintf(texts[["enrich_counts_reference_floor"]],
                100 * as.numeric(s(route$floor))))
        return(paste0(base, switch(lookup$state,
            recorded = sprintf(texts[["enrich_counts_lookup"]], lookup$recognised, lookup$unrecognised),
            unavailable = texts[["enrich_counts_lookup_unavailable"]],
            texts[["enrich_counts_lookup_not_recorded"]]), reference))
    }
    in_table <- as.integer(s(entry$mapping_counts$in_table))
    paste0(base, if (is.na(in_table)) texts[["enrich_counts_in_table_not_recorded"]] else
        sprintf(texts[["enrich_counts_in_table"]], in_table))
}

#' KIT-429: a record entry's STRING look-up counts as plain integers, in `integrationStringLookupCounts()`'s form.
#' @noRd
integrationRecordLookup <- function(service) {
    s <- integrationRecordScalar
    state <- as.character(s(service$identifier_lookup$state))
    if (!isTRUE(state %in% c("recorded", "unavailable"))) state <- "not_recorded"
    list(state = state, sent = as.integer(s(service$identifier_lookup$sent %||% service$identifiers)),
        recognised = as.integer(s(service$identifier_lookup$recognised)),
        unrecognised = as.integer(s(service$identifier_lookup$unrecognised)))
}

#' KIT-429: the Methods sentence of a STRING entry's name look-up, one for each of its three states.
#' @noRd
integrationRecordLookupSentence <- function(service, texts = integrationRecordTexts()) {
    lookup <- integrationRecordLookup(service)
    switch(lookup$state,
        recorded = sprintf(texts[["methods_enrich_string_lookup"]], lookup$recognised, lookup$sent, lookup$unrecognised),
        unavailable = sprintf(texts[["methods_enrich_string_lookup_unavailable"]], lookup$sent),
        texts[["methods_enrich_string_lookup_not_recorded"]])
}

#' The record's sentence on what is listed of STRING's terms (KIT-357 I04, DRAFT wording of decision D12).
#' @param entry An entry of the record's enrichment block.
#' @noRd
integrationRecordStringNote <- function(entry, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    by_category <- unlist(entry$terms_by_category)
    by_category <- if (length(by_category)) by_category[order(-by_category, names(by_category))] else integer(0)
    sprintf(texts[["enrich_string_kept"]], as.integer(s(entry$terms_returned)),
        paste(sprintf("%s: %d", names(by_category), as.integer(by_category)), collapse = "; "),
        format(s(entry$answer_bytes), big.mark = ",", scientific = FALSE))
}

#' An entry's settings as the record keeps them (VAL-1206 APP-05): the organism settings of a database the entry did not use
#' are left out (a STRING entry has no KEGG organism or Reactome organism, a KEGG entry no Reactome organism and none of STRING's
#' species, FDR and rank direction, a Reactome entry no KEGG organism and none of STRING's), so that the human defaults are not recorded for an analysis that did not use them. The stored entry, and
#' so the replay, is unchanged.
#' @param settings The entry's settings.
#' @param database `string`, `kegg` or `reactome`.
#' @noRd
integrationRecordEnrichmentSettings <- function(settings, database) {
    string_only <- c("string_species", "string_fdr", "string_rank_direction")
    unused <- switch(as.character(database), string = c("kegg_organism", "reactome_organism"),
        kegg = c("reactome_organism", string_only), reactome = c("kegg_organism", string_only), character())
    settings[setdiff(names(settings), unused)]
}

#' The enrichment entries of the record (KIT-141): per entry the settings, the direction, the counts, the service and
#' release, the family and number of tests, and the terms (as rows). Read from the store; plain values. STRING's terms
#' are the short columns without the "Publications" rows (KIT-357 I04).
#' @param context The owner's context.
#' @param export The model's entry of the head.
#' @return A list of entries (empty when none).
#' @noRd
integrationRecordEnrichmentBlock <- function(context, export) {
    entries <- export$enrichment %||% list()
    unname(lapply(entries, function(entry) {
        value <- tryCatch(hydrateSavedWorkflowEntity(context$store, entry$reference)$value, error = function(error) NULL)
        if (!is.list(value)) return(list(factor = entry$factor, view = entry$view, database = entry$database, complete = FALSE))
        terms <- as.data.frame(value$terms)
        string <- identical(value$database, "string")
        kept <- if (string) integrationRecordStringTerms(terms)
        if (string) terms <- kept$rows
        c(list(factor = value$factor, view = value$view, omic = value$omic, database = value$database, complete = TRUE,
            settings = integrationRecordEnrichmentSettings(entry$settings, value$database), direction = value$direction, ranking_counts = value$ranking_counts,
            mapping_counts = value$mapping_counts, mapping_rule = value$mapping_rule, service = value$service,
            stored_sha256 = entry$stored$sha256, family = value$family,
            # VAL-1206 APP-05: the number of rows of the answer or table (STRING's terms returned, publications included; the
            # pathways of the downloaded table), which is not a count of tests made: it was `tests` in earlier records.
            terms_in_table = value$tests, entity_id = entry$reference$entity_id,
            # KIT-183: the test (absent: the pre-ranked test), its counts and design, the factor's strength, the values.
            # KIT-191: exactly `test` (`value$test` would partially match the pre-ranked product's `tests`, the count).
            test = value[["test", exact = TRUE]] %||% (if (!identical(value$database, "string")) "gsea"),
            test_counts = value$test_counts,
            design_columns = value$design_columns, design_covariates = value$design_covariates,
            # KIT-184: what a design with the removed RUV factors was made of (absent without them).
            design_detail = value$design_detail,
            # KIT-191: the permutation test's seed, reorderings, unchanged draws and smallest p-value.
            permutation = value$permutation,
            factor_r2_percent = entry$factor_r2_percent, largest_r2_percent = entry$largest_r2_percent,
            input_matrix = entry$input_matrix,
            terms = unname(lapply(seq_len(nrow(terms)), function(i) lapply(as.list(terms[i, , drop = FALSE]), function(x)
                if (is.factor(x)) as.character(x) else x)))),
            if (string) c(kept[c("terms_returned", "terms_by_category", "publications_terms", "columns_dropped", "answer_bytes")],
                list(terms_note = integrationRecordStringNote(kept))),
            # KIT-433: only the reference organism route has one; other entries keep their shape.
            if (!is.null(value$reference_route)) list(reference_route = value$reference_route))
    }))
}

#' The enrichment entries as the record's two sheets (KIT-141): one row per enrichment, and one row per term.
#' @param block The record's integration block.
#' @return `list(summary, terms)`, headers from `integrationRecordTexts()`.
#' @noRd
integrationRecordEnrichmentTables <- function(block, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    entries <- Filter(function(entry) isTRUE(as.logical(s(entry$complete))), block$enrichment %||% list())
    text <- function(value) { value <- s(value); if (is.na(value)) texts[["not_recorded"]] else as.character(value) }
    summary <- lapply(entries, function(entry) {
        service <- entry$service
        release <- if (identical(s(entry$database), "string")) sprintf(texts[["enrich_string_release"]], text(service$version$string_version),
            text(service$host)) else text(service$release)
        data.frame(factor = text(entry$factor), view = text(entry$view), database = integrationEnrichmentDatabaseName(s(entry$database)),
            release = release, ranking = integrationRecordEnrichmentRanking(entry, texts),
            direction = sprintf(texts[["enrich_direction_value"]], text(entry$direction$feature_id), text(entry$direction$view),
                as.integer(s(entry$direction$sign))),
            features = integrationRecordCountsText(entry, texts),
            tests = as.character(as.integer(integrationRecordTermsInTable(entry))), family = text(entry$family), checksum = text(entry$stored_sha256),
            strength = integrationEnrichmentStrengthText(entry, texts),
            # KIT-357 I04: what the record lists of STRING's terms (empty for KEGG and Reactome).
            kept = if (identical(s(entry$database), "string") && !is.na(s(entry$terms_returned))) integrationRecordStringNote(entry, texts) else "",
            stringsAsFactors = FALSE)
    })
    # Without an enrichment, one row saying so.
    none <- function(n) as.data.frame(as.list(c(texts[["none_recorded"]], rep("", n - 1L))), stringsAsFactors = FALSE)
    summary <- if (length(summary)) do.call(rbind, summary) else none(12L)
    names(summary) <- unname(texts[c("col_factor", "col_view", "col_enrich_database", "col_enrich_release", "col_enrich_ranking",
        "col_enrich_direction", "col_enrich_features", "col_enrich_tests", "col_enrich_family", "col_checksum",
        "col_enrich_strength", "col_enrich_kept")])
    terms <- lapply(entries, function(entry) {
        rows <- integrationRecordFrame(entry$terms)
        if (!nrow(rows)) return(NULL)
        string <- identical(s(entry$database), "string")
        pick <- function(name) if (name %in% names(rows)) as.character(rows[[name]]) else rep(NA_character_, nrow(rows))
        data.frame(factor = text(entry$factor), view = text(entry$view), database = integrationEnrichmentDatabaseName(s(entry$database)),
            term = if (string) pick("termID") else pick("ID"), description = if (string) pick("termDescription") else pick("Description"),
            category = if (string) pick("category") else "", score = if (string) pick("enrichmentScore") else
                if ("effect" %in% names(rows)) pick("effect") else pick("NES"),
            fdr = if (string) pick("falseDiscoveryRate") else pick("p.adjust"), stringsAsFactors = FALSE)
    })
    terms <- do.call(rbind, Filter(Negate(is.null), terms))
    if (is.null(terms)) terms <- none(8L)
    names(terms) <- unname(texts[c("col_factor", "col_view", "col_enrich_database", "col_enrich_term", "col_enrich_description",
        "col_enrich_category", "col_enrich_score", "col_enrich_fdr")])
    rownames(summary) <- NULL
    rownames(terms) <- NULL
    list(summary = summary, terms = terms)
}

#' KIT-183: an entry's "How features were ranked" cell: STRING keeps today's text (with `enrich_string_test_note` when
#' a test was given and ignored); the pre-ranked test keeps today's; a correlated test names the regression, the
#' number of samples and of identifiers used, and the test.
#' @param entry An entry of the record's enrichment block (or of the head, with `settings`).
#' @noRd
integrationRecordEnrichmentRanking <- function(entry, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    ranking <- sprintf(texts[["enrich_ranking_value"]], as.character(s(entry$settings$correlation_method)),
        as.integer(s(entry$settings$min_samples)))
    if (identical(s(entry$database), "string")) {
        if (isTRUE(as.logical(s(entry$settings$test_ignored)))) ranking <- paste0(ranking, "; ", texts[["enrich_string_test_note"]])
        return(ranking)
    }
    test <- s(entry[["test", exact = TRUE]])
    if (!isTRUE(test %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS)) return(ranking)
    samples <- as.integer(s(entry$test_counts$samples))
    universe <- as.integer(s(entry$test_counts$universe))
    if (!test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) return(sprintf(texts[[paste0("enrich_ranking_value_", test)]],
        samples, universe))
    # KIT-184 (5.5, D04): a test that has a design names its form, read from the entry's product: with the removed RUV
    # factors the regression's own text, and for either form the label.
    form <- integrationEnrichmentEntryForm(entry)
    ranking <- if (form$adjusted) {
        sprintf(texts[[paste0("enrich_ranking_value_", test, "_ruv")]], form$factors, samples,
            as.integer(s(entry$design_detail$residual_df)), universe)
    } else {
        sprintf(texts[[paste0("enrich_ranking_value_", test)]], samples, universe)
    }
    paste0(ranking, ". ", form$label)
}

#' KIT-184 (5.5): the form of an entry of a test that has a design, read from its product, never from its key or its
#' request: adjusted for the removed RUV factors when the product's `design_covariates` is not `"none"` (an entry stored
#' before KIT-184 has `"none"`, or none: not adjusted), the number of factors in the design, and the label.
#' @param entry A product, or an entry of the record's enrichment block (`design_covariates`, `design_detail`).
#' @param texts Texts holding `enrich_adjust_label_yes` and `enrich_adjust_label_no`.
#' @return `list(adjusted, factors, label)`.
#' @noRd
integrationEnrichmentEntryForm <- function(entry, texts = integrationGuiTexts()) {
    s <- integrationRecordScalar
    declared <- s(entry$design_covariates)
    adjusted <- !is.na(declared) && !identical(as.character(declared), "none")
    factors <- if (adjusted) as.integer(s(entry$design_detail$k_design)) else 0L
    list(adjusted = adjusted, factors = factors, label = if (adjusted) sprintf(texts[["enrich_adjust_label_yes"]], factors) else
        texts[["enrich_adjust_label_no"]])
}

#' KIT-183: a percentage of variance explained as the texts print it: one decimal, below 0.05 % "less than 0.1 %".
#' @noRd
integrationEnrichmentPercent <- function(x) {
    x <- as.numeric(x)
    if (is.na(x)) return(NA_character_)
    if (x < 0.05) "less than 0.1 %" else sprintf("%.1f %%", x)
}

#' KIT-183: `enrich_factor_strength` with an entry's two numbers; empty for STRING and for an entry without them.
#' @param entry An entry with `database`, `factor_r2_percent` and `largest_r2_percent`.
#' @param texts Texts holding `enrich_factor_strength`.
#' @noRd
integrationEnrichmentStrengthText <- function(entry, texts) {
    s <- integrationRecordScalar
    own <- s(entry$factor_r2_percent)
    largest <- s(entry$largest_r2_percent)
    if (identical(s(entry$database), "string") || is.na(own) || is.na(largest)) return("")
    # KIT-191: the figure of the entry's own test and the data set's kind (row E of the evidence table).
    test <- integrationEnrichmentEntryTest(entry)
    if (is.na(test)) return("")
    omic <- s(entry$omic)
    if (is.na(omic)) omic <- s(entry$settings$omic)
    kind <- integrationEnrichmentEvidenceKind(omic)
    sprintf(texts[["enrich_factor_strength"]], integrationEnrichmentPercent(own), integrationEnrichmentPercent(largest),
        texts[[paste0("enrich_strength_kind_", if (identical(omic, "lipidomics")) "lipids" else kind)]],
        texts[[paste0("enrich_strength_terms_", kind)]], integrationEnrichmentEvidenceValue(kind, test, "E", short = TRUE),
        texts[[paste0("enrich_test_phrase_", test)]])
}

#' KIT-191: an entry's test among the offered ones: the declared test first (the head's `settings$test`, which the
#' record's block carries too), then the block's `test`; an entry without one (made before KIT-183) is the pre-ranked
#' test. AUDIT-KIT-191-impl I03: a block made by KIT-183's merged code holds the pre-ranked product's count of tests in
#' `test`, and a value that is none of the offered tests gives NA (no figure is shown for it), never camera's.
#' @noRd
integrationEnrichmentEntryTest <- function(entry) {
    s <- integrationRecordScalar
    test <- s(entry$settings[["test", exact = TRUE]])
    if (is.na(test)) test <- s(entry[["test", exact = TRUE]])
    if (is.na(test)) return("gsea")
    if (!test %in% INTEGRATION_ENRICHMENT_TESTS_OFFERED) return(NA_character_)
    test
}

#' KIT-191: the kind of simulated data whose figures apply to a data set of `omic` (lipids take the metabolites'
#' figures, labelled: no lipid data were simulated).
#' @noRd
integrationEnrichmentEvidenceKind <- function(omic) {
    if (isTRUE(omic %in% c("proteomics", "transcriptomics"))) "genes_proteins" else "metabolites"
}

#' KIT-191: one cell of `INTEGRATION_ENRICHMENT_TEST_EVIDENCE` (NA when absent); `short` drops the 95 % interval and
#' puts the pre-ranked test's figure on correlated terms in brackets.
#' @noRd
integrationEnrichmentEvidenceValue <- function(kind, test, measure, samples = 12L, short = FALSE) {
    e <- INTEGRATION_ENRICHMENT_TEST_EVIDENCE
    x <- e$value_text[e$kind == kind & e$test == test & e$samples == samples & e$measure == measure]
    if (length(x) != 1L) return(NA_character_)
    if (short) {
        x <- sub(" \\((largest: )?95 % interval [^)]*\\)", "", x)
        x <- sub("; (terms whose features vary together: .*)$", " (\\1)", x)
    }
    x
}

#' KIT-191 (5.4): the rows of the evidence table the tab shows for a kind of data set, at 12 biological samples.
#' @noRd
integrationEnrichmentEvidenceRows <- function(kind) {
    if (identical(kind, "genes_proteins")) c("A", "B", "D", "E", "G", "H") else c("A", "B", "D", "E", "C3", "I")
}

#' KIT-191 (5.4): the record's sheet of the evidence table, every row of both kinds, when the record holds a KEGG,
#' Reactome or Gene Ontology entry.
#' @param texts Texts holding `col_evidence_*` and the measures' and kinds' names.
#' @noRd
integrationRecordEvidenceTable <- function(texts = integrationRecordTexts()) {
    e <- INTEGRATION_ENRICHMENT_TEST_EVIDENCE
    measure <- ifelse(e$measure == "E", paste0("enrich_evidence_E_", e$kind), paste0("enrich_evidence_", e$measure))
    out <- data.frame(unname(texts[paste0("enrich_evidence_kind_", e$kind)]), unname(texts[paste0("enrich_test_phrase_",
        e$test)]), e$samples, unname(texts[measure]), e$value_text, e$applies_to, e$source, stringsAsFactors = FALSE)
    names(out) <- unname(texts[c("col_evidence_kind", "col_evidence_test", "col_evidence_samples", "col_evidence_measure",
        "col_evidence_value", "col_evidence_applies", "col_evidence_source")])
    out
}

#' A database's name as shown.
#' @noRd
integrationEnrichmentDatabaseName <- function(database) {
    switch(as.character(database), string = "STRING", kegg = "KEGG", reactome = "Reactome", as.character(database))
}

#' KIT-433: the Methods sentence of the reference organism route (and the floor sentence), from the record's entry; NULL
#' for an entry without the route.
#' @param entry An entry of the record's enrichment block.
#' @noRd
integrationMethodsReferenceRoute <- function(entry, texts = integrationRecordTexts()) {
    route <- entry$reference_route
    if (is.null(route)) return(NULL)
    s <- integrationRecordScalar
    # I433-03: the mapping's own settings and identity checksum, "not recorded" for a table written before they were carried.
    text <- function(x) {
        x <- as.character(s(x))
        if (length(x) != 1L || is.na(x) || !nzchar(x)) texts[["methods_enrich_reference_not_recorded"]] else x
    }
    identity_floor <- as.character(s(route$min_identity))
    identity_floor <- if (length(identity_floor) != 1L || is.na(identity_floor) || !nzchar(identity_floor)) {
        texts[["methods_enrich_reference_not_recorded"]]
    } else if (identical(identity_floor, "none")) {
        "no minimum identity"
    } else {
        sprintf("a minimum identity of %s %%", identity_floor)
    }
    paste(c(sprintf(texts[["methods_enrich_reference"]], as.character(s(route$name)), as.character(s(route$upid)),
        as.character(s(route$release)), text(route$coverage), text(route$evalue), identity_floor,
        as.character(s(route$string_species)), as.integer(s(route$resolved)),
        as.integer(s(route$features)), 100 * as.numeric(s(route$share)), as.integer(s(route$ambiguous)),
        integrationReferenceNoMatchText(route, texts[["methods_enrich_no_match"]], texts[["methods_enrich_no_match_split"]]),
        as.integer(s(route$duplicated)), text(route$identity_sha256),
        integrationReferenceColumnsSha(route), as.character(s(route$xref_sha256))),
        if (isTRUE(as.logical(s(route$below_floor)))) sprintf(texts[["methods_enrich_reference_floor"]],
            100 * as.numeric(s(route$floor)))), collapse = " ")
}

#' The methods paragraph's sentences on the enrichment (KIT-141), from the record: per database used, the ranking, the
#' direction, the mapping and the service or tables with their release, and the family of the multiple-testing
#' correction.
#' @param block The record's integration block.
#' @return A character vector (empty without enrichment).
#' @noRd
integrationMethodsEnrichment <- function(block, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    entries <- Filter(function(entry) isTRUE(as.logical(s(entry$complete))), block$enrichment %||% list())
    if (!length(entries)) return(character())
    first <- entries[[1L]]
    sentences <- sprintf(texts[["methods_enrich_ranking"]], as.character(s(first$settings$correlation_method)),
        as.integer(s(first$settings$min_samples)))
    for (entry in entries) {
        service <- entry$service
        database <- s(entry$database)
        test <- s(entry[["test", exact = TRUE]])
        sentences <- c(sentences, if (identical(database, "string")) paste(c(sprintf(texts[["methods_enrich_string"]], s(entry$factor),
            s(entry$view), as.integer(s(entry$mapping_counts$mapped)), as.character(s(service$version$string_version)),
            as.character(s(service$species)), as.character(s(service$queried_at))),
            integrationRecordLookupSentence(service, texts), integrationMethodsReferenceRoute(entry, texts)),
            collapse = " ") else
            if (isTRUE(test %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS)) {
                # KIT-183: the correlated test's sentence, composed from its name and settings fragments; KIT-191: the
                # permutation test's name holds its number of reorderings (twice) and its settings its seed first.
                counts <- entry$test_counts
                name <- texts[[paste0("methods_test_name_", test)]]
                numbers <- list(as.integer(s(counts$samples)), as.integer(s(counts$universe)),
                    as.integer(s(entry$mapping_counts$mapped)))
                if (identical(test, "permutation")) {
                    reorderings <- as.integer(s(entry$permutation$permutations))
                    name <- sprintf(name, reorderings, reorderings)
                    numbers <- c(list(as.integer(s(service$seed))), numbers)
                }
                settings <- do.call(sprintf, c(list(texts[[paste0("methods_test_settings_", test)]]), numbers))
                # KIT-184 (5.5): for a test that has a design, what stands beside the intercept in its model.
                if (test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) {
                    settings <- integrationMethodsCovariates(settings, entry, texts)
                }
                sentence <- sprintf(texts[[paste0("methods_enrich_", test)]], s(entry$factor), s(entry$view),
                    integrationEnrichmentDatabaseName(database), name, settings,
                    as.character(s(service$release)), as.character(s(service$organism)), as.integer(s(service$min_set_size)),
                    as.integer(s(service$max_set_size)), as.integer(s(service$pathways_testable)))
                # VAL-115 (3): the permutation's floor, as the tab states it.
                if (identical(test, "permutation")) {
                    clause <- integrationMethodsPermutationFloor(entry$permutation, as.integer(integrationRecordTermsInTable(entry)), texts)
                    if (length(clause)) sentence <- paste(sentence, clause)
                }
                sentence
            } else
            sprintf(texts[["methods_enrich_pathway"]], s(entry$factor), s(entry$view), integrationEnrichmentDatabaseName(database),
                as.integer(s(entry$mapping_counts$mapped)), as.character(s(service$release)), as.character(s(service$organism)),
                as.integer(s(service$min_set_size)), as.integer(s(service$max_set_size)), as.integer(s(service$pathways_testable)),
                as.integer(s(service$seed))))
    }
    # KIT-191: a factor, data set and database with more than one test's entry says so, once.
    sentences <- c(sentences, integrationMethodsSeveralTests(entries, texts))
    # KIT-183: the limits, once, when the record holds a KEGG or Reactome entry; KIT-191: one clause per test used and
    # kind of data set. KIT-184: with the clause on the removed RUV factors when the model was trained on RUV-corrected
    # values (each entry keeps the values its model was trained on) or any KEGG or Reactome entry has the adjustment,
    # whatever the model was trained on (implementation audit K184-I02: the limit is stated wherever it applies).
    ruv_clause <- any(vapply(entries, function(entry) identical(as.character(s(entry$input_matrix)), "ruv_corrected") ||
        (!identical(s(entry$database), "string") && integrationEnrichmentEntryForm(entry)$adjusted), logical(1)))
    c(sentences, integrationMethodsEnrichmentLimits(entries, texts, ruv_clause),
        texts[["methods_enrich_family"]])
}

#' KIT-184 (5.5): the settings fragment of a test that has a design, with what stands beside the intercept in its
#' model. With the removed RUV factors in the design, the words "an intercept and no other covariate" give way to
#' `methods_test_covariates_ruv` (followed, for an approximate set of factors, by
#' `methods_test_covariates_ruv_approximate` with the share, and, for a model trained on the values before RUV, by
#' `methods_test_covariates_model_uncorrected`); without them on a model trained on RUV-corrected values, to
#' `methods_test_covariates_ruv_off`; otherwise the fragment is as it was.
#' @param settings The formatted `methods_test_settings_<test>` fragment.
#' @param entry The record's enrichment entry (`design_covariates`, `design_detail`, `input_matrix`).
#' @noRd
integrationMethodsCovariates <- function(settings, entry, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    trained_corrected <- identical(as.character(s(entry$input_matrix)), "ruv_corrected")
    form <- integrationEnrichmentEntryForm(entry)
    plain <- "an intercept and no other covariate"
    if (form$adjusted) {
        detail <- entry$design_detail
        fragment <- sprintf(texts[["methods_test_covariates_ruv"]], form$factors, as.integer(s(detail$features)),
            as.character(s(detail$input_sha256)), as.integer(s(detail$residual_df)))
        # VAL-58 (6): an approximate set of factors is said so, with the share as the tab prints it.
        if (identical(as.character(s(detail$status)), "approximate")) {
            fragment <- paste0(fragment, sprintf(texts[["methods_test_covariates_ruv_approximate"]],
                integrationEnrichmentPercent(100 * as.numeric(s(detail$share)))))
        }
        if (!trained_corrected) fragment <- paste0(fragment, texts[["methods_test_covariates_model_uncorrected"]])
        return(sub(plain, fragment, settings, fixed = TRUE))
    }
    if (trained_corrected) return(sub(plain, texts[["methods_test_covariates_ruv_off"]], settings, fixed = TRUE))
    settings
}

#' KIT-191 (VAL-115 (3)): the permutation's floor in its Methods sentence: the smallest attainable p-value as the exact
#' fraction (`integrationEnrichmentFloorFraction()`) and the smallest number of pathways BH can call together, or the
#' `_none` form when the floor is above 0.05. NULL without the product's `permutation` or without pathways tested.
#' @param permutation The record block's `permutation` (`permutations`, `identity_draws`).
#' @param terms The pathways tested (m).
#' @noRd
integrationMethodsPermutationFloor <- function(permutation, terms, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    d <- as.numeric(s(permutation$identity_draws))
    B <- as.numeric(s(permutation$permutations))
    if (is.null(permutation) || is.na(d) || is.na(B) || !isTRUE(terms > 0L)) return(NULL)
    fraction <- integrationEnrichmentFloorFraction(d, B)
    if (20 * (1 + d) > 1 + B) return(sprintf(texts[["methods_enrich_permutation_floor_none"]], fraction))
    sprintf(texts[["methods_enrich_permutation_floor"]], fraction, as.integer(terms), integrationEnrichmentFloorMinimum(d, B,
        terms))
}

#' KIT-191 (5.2 step 8): the smallest number of terms BH at 5 % can call together, k_min = ceiling(m (1 + d) /
#' (0.05 (1 + B))), in whole numbers as ceiling(20 m (1 + d) / (1 + B)).
#' @noRd
integrationEnrichmentFloorMinimum <- function(identity_draws, permutations, terms) {
    numerator <- 20 * as.numeric(terms) * (1 + as.numeric(identity_draws))
    as.integer((numerator + as.numeric(permutations)) %/% (1 + as.numeric(permutations)))
}

#' KIT-191 (I01; the form confirmed by the owner, VAL-115 (2)): the smallest attainable p-value (1 + d) / (1 + B) as
#' printed, the exact fraction with thousands separated ("1/1,001"). The one place the form is set.
#' @noRd
integrationEnrichmentFloorFraction <- function(identity_draws, permutations) {
    paste0(format(1 + as.numeric(identity_draws), big.mark = ",", scientific = FALSE, trim = TRUE), "/",
        format(1 + as.numeric(permutations), big.mark = ",", scientific = FALSE, trim = TRUE))
}

#' KIT-191 (5.4): the limits paragraph of the Methods, composed from the tests and kinds of data set of the record's
#' KEGG, Reactome (and Gene Ontology) entries: the opening, one clause per test and kind with its rows A, B and E of
#' the evidence table, the closing.
#' @param entries The record's complete enrichment entries.
#' @param ruv_clause KIT-184: TRUE when the record's model was trained on RUV-corrected values or an entry has the
#'   adjustment for removed RUV factors: the closing then holds the clause on the removed RUV factors
#'   (`methods_enrich_limits_ruv`) before its last sentence.
#' @noRd
integrationMethodsEnrichmentLimits <- function(entries, texts = integrationRecordTexts(), ruv_clause = FALSE) {
    s <- integrationRecordScalar
    # KIT-429: STRING makes the same independence assumption; its clause stands once, after the pathway tests' paragraph.
    string_clause <- if (any(vapply(entries, function(entry) identical(s(entry$database), "string"), logical(1)))) {
        texts[["methods_enrich_limits_string"]]
    }
    pathway <- Filter(function(entry) !identical(s(entry$database), "string"), entries)
    pathway <- Filter(function(entry) !is.na(integrationEnrichmentEntryTest(entry)), pathway)
    if (!length(pathway)) return(string_clause %||% character())
    pairs <- unique(do.call(rbind, lapply(pathway, function(entry) {
        omic <- s(entry$omic)
        data.frame(test = integrationEnrichmentEntryTest(entry), kind = integrationEnrichmentEvidenceKind(omic),
            lipids = identical(omic, "lipidomics"), stringsAsFactors = FALSE)
    })))
    order_tests <- match(pairs$test, INTEGRATION_ENRICHMENT_TESTS_OFFERED)
    pairs <- pairs[order(order_tests, pairs$kind, pairs$lipids), , drop = FALSE]
    clauses <- vapply(seq_len(nrow(pairs)), function(i) {
        test <- pairs$test[[i]]
        kind <- pairs$kind[[i]]
        figure <- function(measure) integrationEnrichmentEvidenceValue(kind, test, measure, short = TRUE)
        sprintf(texts[["methods_enrich_limits_clause"]], texts[[paste0("enrich_test_phrase_", test)]],
            texts[[paste0("enrich_strength_kind_", if (pairs$lipids[[i]]) "lipids" else kind)]], figure("A"), figure("B"),
            texts[[paste0("enrich_strength_terms_", kind)]], figure("E"))
    }, character(1))
    c(paste0(texts[["methods_enrich_limits_tests"]], " ", paste(clauses, collapse = "; "), ". ",
        texts[["methods_enrich_limits_end"]], " ", if (ruv_clause) paste0(texts[["methods_enrich_limits_ruv"]], " "),
        texts[["methods_enrich_limits_family"]]), string_clause)
}

#' KIT-191 (5.4, A15): one sentence per factor, data set and database with more than one test's entry.
#' @noRd
integrationMethodsSeveralTests <- function(entries, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    pathway <- Filter(function(entry) !identical(s(entry$database), "string"), entries)
    if (!length(pathway)) return(character())
    key <- vapply(pathway, function(entry) paste(s(entry$factor), s(entry$view), s(entry$database), sep = "|"), character(1))
    out <- character()
    for (k in unique(key)) {
        group <- pathway[key == k]
        tests <- unique(vapply(group, integrationEnrichmentEntryTest, character(1)))
        tests <- tests[!is.na(tests)]
        if (length(tests) < 2L) next
        tests <- tests[order(match(tests, INTEGRATION_ENRICHMENT_TESTS_OFFERED))]
        first <- group[[1L]]
        out <- c(out, sprintf(texts[["methods_enrich_several_tests"]], s(first$factor), s(first$view),
            integrationEnrichmentDatabaseName(s(first$database)), length(tests),
            paste(unname(texts[paste0("enrich_test_phrase_", tests)]), collapse = ", ")))
    }
    out
}

# --- The replay (audit ENG-15) ---

#' (DRAFT wording for the owner.) The note of a replay row on the release of the pathway tables (KIT-352): empty when the recorded and the repeated
#' release are the same or one is not known; otherwise it says that they differ, in plain words. A record made before
#' KIT-352 holds KEGG's old form (`KEGG Release 116.0+/11-21`), a newer one the form of `integrationKeggReleaseMarker()`.
#' @noRd
integrationReplayReleaseNote <- function(recorded, repeated) {
    one <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    if (!one(recorded) || !one(repeated) || identical(recorded, repeated)) return("")
    sprintf("The tables now come from another release (recorded: %s; now: %s), so the terms may differ for that reason.",
        recorded, repeated)
}

#' Repeat the recorded enrichments on a replayed model (KIT-141): each recorded enrichment is run again on the replay's
#' store with its recorded settings, by default from the recorded STRING answer or KEGG/Reactome tables (no network);
#' with `mode = "query_again"` STRING is queried again (`api_key`) and the tables downloaded again (`download`), and the
#' differences reported. The ranking and the terms are compared with the recorded ones (`integrationCompareTable`).
#' @param manager The replay's owner (a model accepted).
#' @param recorded `integrationRecordedEnrichment()`'s value.
#' @param mode `recorded` or `query_again`.
#' @param api_key The STRING key (`query_again` only).
#' @param query,download The STRING client and the downloader (tests pass stand-ins).
#' @param tolerance The relative tolerance.
#' @return `data.frame(enrichment, mode, ranking_equal, terms_equal, terms_identical, terms_only_recorded,
#'   terms_only_repeated, note)`.
#' @noRd
integrationReplayEnrichment <- function(manager, recorded, mode = c("recorded", "query_again"), api_key = NULL,
    query = integrationStringRankedEnrichment, download = integrationEnrichmentDownload, tolerance = 1e-5) {
    mode <- match.arg(mode)
    rows <- lapply(names(recorded), function(key) {
        item <- recorded[[key]]
        settings <- item$entry$settings
        parameters <- list(factor = settings$factor, view = settings$view, database = settings$database)
        for (name in names(integrationEnrichmentParameterSpec())) parameters[[name]] <- settings[[name]]
        if (!is.na(settings$id_column %||% NA)) parameters$id_column <- settings$id_column
        database <- settings$database
        # KIT-183: an entry replays with the test it was made with; a KEGG or Reactome entry without one (made before
        # KIT-183) is a pre-ranked entry, never the current default. STRING ignores the test (its stored NA removed).
        parameters$test <- if (identical(database, "string")) NULL else settings$test %||% "gsea"
        # KIT-184 (7.4; VAL-62): an entry of a test that has a design replays in the form it was saved in; one without
        # the setting (stored before KIT-184) replays without the adjustment, stated here and not left to the setting's
        # default (which is off as well, VAL-160). The other tests and STRING take none.
        parameters$adjust_ruv_factors <- if (isTRUE(parameters$test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS)) {
            settings$adjust_ruv_factors %||% FALSE
        }
        mapping <- NULL
        response <- NULL
        if (identical(database, "string")) {
            if (mode == "recorded") response <- integrationServiceResponseFromTable(item$stored)
        } else {
            # KIT-357: a refused download is this row's note, like a refused run; anything else is raised.
            mapping <- tryCatch(if (mode == "recorded") c(lapply(item$entry$mapping, identity), list(table = item$stored)) else
                if (database == "kegg") integrationDownloadKeggMapping(settings$kegg_organism, download) else
                    integrationDownloadReactomeMapping(download),
                integration_refused = function(condition) condition)
        }
        outcome <- if (inherits(mapping, "condition")) mapping else
            tryCatch(runIntegrationEnrichment(manager, parameters, api_key = api_key, mapping = mapping,
                response = response, query = query, host = item$value$service$host %||% INTEGRATION_STRING_DEFAULT_HOST),
                integration_enrichment_refused = function(condition) condition)
        ranking_cmp <- NULL
        if (inherits(outcome, "condition")) {
            return(data.frame(enrichment = key, mode = mode, ranking_equal = NA, terms_equal = FALSE, terms_identical = FALSE,
                terms_only_recorded = NA_integer_, terms_only_repeated = NA_integer_, note = conditionMessage(outcome),
                stringsAsFactors = FALSE))
        }
        ranking_cmp <- integrationCompareTable("ranking", item$ranking$ranking, outcome$ranking$value$ranking, tolerance)
        a <- as.data.frame(item$value$terms)
        b <- as.data.frame(outcome$run$value$terms)
        id <- if (identical(database, "string")) "termID" else "ID"
        terms_cmp <- integrationCompareTable("terms", a, b, tolerance)
        data.frame(enrichment = key, mode = mode, ranking_equal = ranking_cmp$within_tolerance,
            terms_equal = terms_cmp$within_tolerance, terms_identical = terms_cmp$identical,
            terms_only_recorded = length(setdiff(a[[id]], b[[id]])), terms_only_repeated = length(setdiff(b[[id]], a[[id]])),
            note = integrationReplayReleaseNote(item$entry$mapping$release, mapping$release), stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

# --- The Enrichment tab's plot and its saved files (VAL-1215 (3)) ---

# VAL-1219 (3): N = 10, the owner's decision (audit of feat-int-enrich-plot, C-1): how many terms the plot draws, the same for STRING, KEGG and
# Reactome. The per-omic module offers no setting for it, so the tab offers none. The threshold and the word cut are the
# per-omic STRING plot's (`plotStringDbEnrichmentResults`: `fdr_threshold = 0.05`, `word_limit = 7`).
INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS <- 10L
INTEGRATION_ENRICHMENT_PLOT_FDR <- 0.05
INTEGRATION_ENRICHMENT_PLOT_WORDS <- 7L
# The version of the drawing, part of the save's identity: a change to what is drawn republishes the files.
INTEGRATION_ENRICHMENT_PLOT_VERSION <- 3L
# The width in characters at which the plot's title is wrapped, so the whole title shows at the saved width.
INTEGRATION_ENRICHMENT_PLOT_TITLE_WIDTH <- 60L
INTEGRATION_ENRICHMENT_PLOT_COLOURS <- c(Positive = "red", Negative = "blue", Both = "black")

#' The terms the plot draws, in the columns `plotEnrichmentBarplot` reads (VAL-1215 (3); VAL-1214 (6.7))
#'
#' The adapter between the integration term tables and the package's bar plot. The terms with an adjusted p-value (STRING:
#' FDR) below 0.05, STRING's category "Publications" left out, are ranked by it across all categories of the data set and
#' the first `INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS` are kept. Ties: STRING the larger enrichment score, then the term ID;
#' KEGG and Reactome the smaller raw p-value, then the ID. The direction is explicit: STRING top is Positive and bottom
#' Negative (only for rank direction -1, the tab's), "both ends" is Both; KEGG and Reactome Up and Down, or the sign of NES.
#' A term whose direction cannot be read is not drawn and is counted (`attr(, "unplaced")`). The label is the description
#' (at most seven words) with its category beside it, and the term ID too where two labels would be the same.
#' @param value The enrichment product (`database`, `terms`, for STRING `service$rank_direction`).
#' @return A data frame (`term`, `qvalue`, `gene_set`, `category`) with the count of terms not drawn for their direction,
#'   or NULL when no term remains.
#' @noRd
integrationEnrichmentPlotTable <- function(value) {
    terms <- as.data.frame(value$terms, stringsAsFactors = FALSE)
    if (!nrow(terms)) return(NULL)
    place <- function(positive, negative, both = rep(FALSE, length(positive))) ifelse(both, "Both", ifelse(positive, "Positive", ifelse(negative, "Negative", NA_character_)))
    if (identical(value$database, "string")) {
        if (!all(c("category", "termID", "termDescription", "enrichmentScore", "falseDiscoveryRate", "direction") %in% names(terms))) return(NULL)
        terms <- terms[!as.character(terms$category) %in% "Publications", , drop = FALSE]
        if (!nrow(terms)) return(NULL)
        # top means high values only for rank direction -1, the one the tab sends; another is not read as Positive.
        top_is_positive <- isTRUE(as.integer(value$service$rank_direction %||% -1L) == -1L)
        table <- data.frame(category = as.character(terms$category), id = as.character(terms$termID),
            description = as.character(terms$termDescription), qvalue = as.numeric(terms$falseDiscoveryRate),
            first = -as.numeric(terms$enrichmentScore), second = 0,
            gene_set = place(top_is_positive & terms$direction %in% "top", top_is_positive & terms$direction %in% "bottom",
                terms$direction %in% "both ends"), stringsAsFactors = FALSE)
    } else {
        if (!all(c("ID", "Description", "p.adjust") %in% names(terms))) return(NULL)
        if ("Direction" %in% names(terms)) {
            sign_up <- terms$Direction %in% "Up"
            sign_down <- terms$Direction %in% "Down"
        } else if ("NES" %in% names(terms)) {
            sign_up <- !is.na(terms$NES) & terms$NES > 0
            sign_down <- !is.na(terms$NES) & terms$NES < 0
        } else {
            sign_up <- sign_down <- rep(FALSE, nrow(terms))
        }
        raw <- if ("pvalue" %in% names(terms)) as.numeric(terms$pvalue) else rep(0, nrow(terms))
        table <- data.frame(category = integrationEnrichmentDatabaseName(value$database), id = as.character(terms$ID),
            description = as.character(terms$Description), qvalue = as.numeric(terms$p.adjust), first = raw, second = 0,
            gene_set = place(sign_up, sign_down), stringsAsFactors = FALSE)
    }
    table <- table[!is.na(table$qvalue) & table$qvalue < INTEGRATION_ENRICHMENT_PLOT_FDR, , drop = FALSE]
    unplaced <- sum(is.na(table$gene_set))
    table <- table[!is.na(table$gene_set), , drop = FALSE]
    if (!nrow(table)) return(NULL)
    table <- table[order(table$qvalue, table$first, table$id, method = "radix"), , drop = FALSE]
    table <- utils::head(table, INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS)
    words <- strsplit(table$description, " ", fixed = TRUE)
    short <- vapply(words, function(x) if (length(x) > INTEGRATION_ENRICHMENT_PLOT_WORDS) {
        paste(c(utils::head(x, INTEGRATION_ENRICHMENT_PLOT_WORDS), "..."), collapse = " ")
    } else paste(x, collapse = " "), "")
    label <- paste0(short, " [", table$category, "]")
    # Two labels the same after the cut would be one bar for the plot's duplicate rule: the ID tells them apart.
    same <- duplicated(label) | duplicated(label, fromLast = TRUE)
    table$term <- ifelse(same, paste0(short, " (", table$id, ") [", table$category, "]"), label)
    table$qvalue <- pmax(table$qvalue, .Machine$double.xmin)
    table <- table[c("term", "qvalue", "gene_set", "category")]
    attr(table, "unplaced") <- unplaced
    table
}

#' The plot's title: the data set and factor, the database and, for KEGG and Reactome, the test (and the adjustment for
#' removed RUV factors where it was made); for STRING, the reference organism route where it was used (audit C-6).
#' @noRd
integrationEnrichmentPlotTitle <- function(value, texts = integrationGuiTexts()) {
    database <- integrationEnrichmentDatabaseName(value$database)
    detail <- if (identical(value$database, "string")) {
        if (!is.null(value$reference_route)) paste(database, texts[["enrich_plot_reference"]], sep = ", ") else database
    } else {
        test <- as.character(value$test %||% "gsea")
        name <- texts[[paste0("enrich_plot_test_", test)]] %||% test
        paste(c(database, name, if (!is.null(value$design_detail)) texts[["enrich_plot_adjusted"]]), collapse = ", ")
    }
    sprintf(texts[["enrich_plot_title"]], value$factor, value$view, detail)
}

#' The enrichment bar plot of one stored result (VAL-1215 (3)): `plotEnrichmentBarplot`, the package's enrichment bar
#' plot, drawn from the product's table (no service call), with its colours named by direction.
#' @param value The enrichment product.
#' @return A ggplot, or NULL when no term passes (`integrationEnrichmentPlotTable`).
#' @noRd
integrationEnrichmentPlot <- function(value, texts = integrationGuiTexts()) {
    table <- integrationEnrichmentPlotTable(value)
    if (is.null(table)) return(NULL)
    plot <- plotEnrichmentBarplot(table[c("term", "qvalue", "gene_set")], legend_title = texts[["enrich_plot_legend"]],
        xlab_string = texts[["enrich_plot_axis"]], legend_colours = INTEGRATION_ENRICHMENT_PLOT_COLOURS)
    title <- paste(strwrap(integrationEnrichmentPlotTitle(value, texts), width = INTEGRATION_ENRICHMENT_PLOT_TITLE_WIDTH), collapse = "\n")
    plot + ggplot2::labs(title = title) + ggplot2::theme(plot.title.position = "plot")
}

#' The height of the plot in inches for `n` bars; the tab shows it at 72 pixels to the inch.
#' @noRd
integrationEnrichmentPlotHeight <- function(n) min(max(2.5 + 0.3 * n, 4), 24)

#' Write one enrichment's terms table and its plot, as PDF and PNG, into staged folders (VAL-1215 (3)). The STRING table is
#' written as the record keeps it (the short columns, without the Publications rows and the member lists).
#' @param value The enrichment product.
#' @param name The files' base name.
#' @param tables_dir,plots_dir The folders.
#' @return `list(tables, figures)`: the files written.
#' @noRd
integrationEnrichmentWriteFiles <- function(value, name, tables_dir, plots_dir, texts = integrationGuiTexts()) {
    terms <- as.data.frame(value$terms)
    if (identical(value$database, "string")) terms <- integrationRecordStringTerms(terms)$rows
    table <- file.path(tables_dir, paste0(name, ".tsv"))
    utils::write.table(terms, table, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    plot <- integrationEnrichmentPlot(value, texts)
    figures <- character()
    if (!is.null(plot)) {
        height <- integrationEnrichmentPlotHeight(nrow(plot$data))
        figures <- file.path(plots_dir, paste0(name, c(".pdf", ".png")))
        for (path in figures) saveFigureFile(path, plot, width = 10, height = height, units = "in", dpi = 300, bg = "white")
    }
    checkWorkflowFigureFiles(c(table, figures), "the enrichment files were not written")
    list(tables = table, figures = figures)
}

INTEGRATION_ENRICHMENT_LABEL <- "integration-enrichment"

#' Save one enrichment run's terms table and plot to the project (VAL-1215 (3)), through the owner's action-output
#' publication and into the folders the Results tab saves to (`results/integration/mofa/{tables,plots}`), as
#' `integrationSaveResults` does. The plot is drawn from the stored answer; no service is called.
#' @param manager The integration owner.
#' @param run `runIntegrationEnrichment`'s value.
#' @param paths `project_dirs$integration`.
#' @return `list(tables, figures, tables_dir, plots_dir)`: the file names and the folders.
#' @noRd
integrationSaveEnrichment <- function(manager, run, paths, texts = integrationGuiTexts()) {
    value <- run$run$value
    entry <- run$entry
    destinations <- list(mofa_tables_dir = paths$mofa_tables_dir %||% file.path(paths$results_dir, "mofa", "tables"),
        mofa_plots_dir = paths$mofa_plots_dir %||% file.path(paths$results_dir, "mofa", "plots"))
    for (dir in destinations) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    name <- gsub("[^A-Za-z0-9_-]", "_", paste0("enrichment_", integrationEnrichmentKey(entry$factor, entry$view, entry$database,
        entry$settings$test, entry$settings$adjust_ruv_factors)))
    identity <- digest::digest(list(schema = "multischolar.integration_enrichment_export.v2", drawing = INTEGRATION_ENRICHMENT_PLOT_VERSION,
        run = entry$reference$entity_id,
        name = name, top = INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS, fdr = INTEGRATION_ENRICHMENT_PLOT_FDR), algo = "sha256")
    display <- withWorkflowStateScope(manager, function() {
        if (is.null(manager$.context$experiment_paths) && is.character(paths$source_dir)) {
            manager$.context$experiment_paths <- list(source_dir = paths$source_dir)
        }
        publishWorkflowActionOutputs(manager, getWorkflowStateReference(manager), INTEGRATION_ENRICHMENT_LABEL, destinations,
            function(staging) withWorkflowShortStaging(staging, function(staged) {
                written <- integrationEnrichmentWriteFiles(value, name, staged$mofa_tables_dir, staged$mofa_plots_dir, texts)
                list(completed = TRUE, tables = basename(written$tables), figures = basename(written$figures))
            }, "the enrichment files could not be copied into the project's staging folder"),
            identity = identity)
    })
    c(display, list(tables_dir = destinations$mofa_tables_dir, plots_dir = destinations$mofa_plots_dir))
}

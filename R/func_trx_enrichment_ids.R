# KIT-432 Part 2 (S-uniprot, gene-level clusterProfiler route for transcriptomics): UniProt looked up by the gene
# identifier itself, matched and aggregated per gene, then assembled into the annotation table the proteomics kernel
# reads. Pure functions and one thin client hook (`trxEnrichmentUniprotFetch`); no wiring, control, record or replay
# here (they wait for KIT-418). All sentences are DRAFT: the owner sets the final wording.
#
# Rules, in order, all decided before any test and independent of p, logFC and sign:
#   1. Request: `gene_exact:<id>` (symbols, locus tags, ORF names), `xref:ensembl-<id>` (vertebrate Ensembl gene ids,
#      version stripped) or `xref:geneid-<n>` (Entrez), always `AND organism_id:<taxon>` (the exact organism), in
#      chunks, every request followed through `Link: rel="next"` to the end.
#   2. Attribution: an entry belongs to an id only through the parsed field that matched (primary, ordered locus or ORF
#      name; Ensembl gene id; Entrez id). A synonym-only match counts only when no entry of that id matches through a
#      primary, ordered locus or ORF name. Partial text hits are discarded and counted.
#   3. One gene, several entries: the union of their GO ids (`Reviewed` is "reviewed" when any entry is).
#   4. Several genes reaching one id: ambiguous, out of the lists and the background, counted.
#   5. One organism only: entries of any other organism are discarded and counted.
#   6. Several data genes on one entry: the gene with the highest logCPM keeps it (ties by id, C locale); a gene that
#      loses any entry leaves entirely ("reduced"), with the id of the gene that kept it.
#   7. An id with no kept entry is unmatched.

#' The UniProt `fields` of the gene query, in the order of the answer's columns (the parser reads columns by position)
#' @noRd
TRX_UNIPROT_GENE_FIELDS <- c("accession", "reviewed", "organism_id", "gene_primary", "gene_synonym", "gene_oln",
    "gene_orf", "go_id", "xref_ensembl_full", "xref_geneid")

#' The vertebrate Ensembl gene id pattern (version suffix optional). Ensembl Genomes ids (Plants, Metazoa, Fungi) are
#' other cross-reference databases and go to `gene_exact:`.
#' @noRd
TRX_ENSEMBL_VERTEBRATE_PATTERN <- "^ENS[A-Z]*G[0-9]{11}(\\.[0-9]+)?$"

#' The identifier type of a whole declared id column
#' @param ids The column's values.
#' @return `"geneid"` (all numeric), `"ensembl"` (all vertebrate Ensembl gene ids) or `"gene_exact"` (everything else,
#'   a mixed column included).
#' @noRd
trxEnrichmentIdType <- function(ids) {
    ids <- trimws(as.character(ids))
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (!length(ids)) return("gene_exact")
    if (all(grepl("^[0-9]+$", ids))) return("geneid")
    if (all(grepl(TRX_ENSEMBL_VERTEBRATE_PATTERN, ids))) return("ensembl")
    "gene_exact"
}

#' One query term of one identifier
#' @noRd
trxEnrichmentUniprotTerm <- function(id, id_type) {
    switch(id_type,
        geneid = paste0("xref:geneid-", id),
        ensembl = paste0("xref:ensembl-", sub("\\.[0-9]+$", "", id)),
        gene_exact = paste0("gene_exact:", if (grepl("^[A-Za-z0-9_.-]+$", id)) id else paste0("\"", gsub("\"", "", id), "\"")),
        stop("unknown identifier type: ", id_type))
}

#' The query strings of a gene id column: `(<term> OR <term> ...) AND organism_id:<taxon>`, in chunks
#' @param ids The identifiers.
#' @param id_type A value of `trxEnrichmentIdType()`.
#' @param taxon The organism's NCBI taxonomy id (the exact organism).
#' @param chunk_size Identifiers per query.
#' @return A character vector, one query per chunk.
#' @noRd
trxEnrichmentUniprotQueries <- function(ids, id_type, taxon, chunk_size = 50L) {
    taxon <- trimws(as.character(taxon))
    if (length(taxon) != 1L || is.na(taxon) || !grepl("^[0-9]+$", taxon)) {
        stop("the taxon must be one NCBI taxonomy id (digits), not ", format(taxon))
    }
    ids <- unique(trimws(as.character(ids)))
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (!length(ids)) return(character())
    chunks <- unname(split(ids, ceiling(seq_along(ids) / chunk_size)))
    vapply(chunks, function(chunk) {
        paste0("(", paste(vapply(chunk, trxEnrichmentUniprotTerm, "", id_type = id_type), collapse = " OR "),
            ") AND organism_id:", taxon)
    }, "")
}

#' One TSV page of the gene query as a data frame whose columns are named by `fields` (read by position), or NULL when
#' the body is not a table of that many columns
#' @noRd
trxUniprotParsePage <- function(body, fields) {
    if (!is.character(body) || length(body) != 1L || !nzchar(trimws(body))) return(NULL)
    table <- tryCatch(utils::read.delim(text = body, sep = "\t", quote = "", stringsAsFactors = FALSE,
        colClasses = "character", na.strings = character(), comment.char = "", check.names = FALSE),
        error = function(e) NULL)
    if (is.null(table) || ncol(table) != length(fields)) return(NULL)
    names(table) <- fields
    table
}

#' The URL of the next page in a `Link` header, or NA
#' @noRd
trxUniprotNextUrl <- function(link) {
    if (is.null(link) || length(link) != 1L || is.na(link) || !grepl("rel=\"next\"", link, fixed = TRUE)) {
        return(NA_character_)
    }
    found <- regmatches(link, regexec("<([^>]+)>;[[:space:]]*rel=\"next\"", link))[[1L]]
    if (length(found) < 2L) NA_character_ else found[[2L]]
}

#' The client hook of the S-uniprot route: every query to the end of its pages
#'
#' A thin default over `buildUniprotSearchRequest()` (its `fields` argument; the retry policy of
#' `UNIPROT_TRANSIENT_STATUSES`) that follows `Link: rel="next"` until there is none. KIT-433's UniProt client replaces
#' this function through the same signature. A request that fails after its retries, a non-200 status or an answer that
#' is not a table of the requested columns makes the answer incomplete: the remaining requests are not sent.
#' @param queries Query strings (`trxEnrichmentUniprotQueries()`).
#' @param fields The `fields` to request (default `TRX_UNIPROT_GENE_FIELDS`).
#' @param progress NULL or `function(done, total)`.
#' @param perform The function that performs a request (tests pass a double).
#' @param page_size The page size (UniProt's maximum is 500).
#' @param max_pages Pages per query before the answer is called incomplete.
#' @return `list(rows, complete, release, pages, queries, failed)`: `rows` a data frame named by `fields` (all pages);
#'   `complete` FALSE when a page failed (`failed`: `query`, `page`, `status`, `reason` one of `request_failed`,
#'   `service_status`, `invalid_response`, and the redacted `detail` of a transport failure); `release` the
#'   `X-UniProt-Release`
#'   header; `pages` the pages fetched.
#' @noRd
trxEnrichmentUniprotFetch <- function(queries, fields = TRX_UNIPROT_GENE_FIELDS, progress = NULL,
                                      perform = httr2::req_perform, page_size = 500L, max_pages = 1000L) {
    rows <- list()
    pages <- 0L
    release <- NA_character_
    failed <- NULL
    for (i in seq_along(queries)) {
        request <- buildUniprotSearchRequest(queries[[i]], size = page_size, fields = paste(fields, collapse = ","))
        page_number <- 0L
        repeat {
            page_number <- page_number + 1L
            pages <- pages + 1L
            detail <- NA_character_
            if (page_number > max_pages) detail <- "the answer has more pages than the limit"
            response <- if (page_number > max_pages) NULL else tryCatch(perform(request), error = function(e) {
                detail <<- uniprotConditionDetail(e)
                NULL
            })
            status <- if (is.null(response)) NA_integer_ else as.integer(httr2::resp_status(response))
            page <- if (identical(status, 200L)) {
                trxUniprotParsePage(httr2::resp_body_string(response, encoding = "UTF-8"), fields)
            }
            if (is.null(page)) {
                reason <- if (is.null(response)) "request_failed" else
                    if (identical(status, 200L)) "invalid_response" else "service_status"
                failed <- list(query = i, page = page_number, status = status, reason = reason, detail = detail)
                break
            }
            rows[[length(rows) + 1L]] <- page
            if (is.na(release)) release <- httr2::resp_header(response, "x-uniprot-release") %||% NA_character_
            next_url <- trxUniprotNextUrl(httr2::resp_header(response, "link"))
            if (is.na(next_url)) break
            request <- applyUniprotRequestPolicy(httr2::request(next_url))
        }
        if (!is.null(failed)) break
        if (is.function(progress)) progress(i, length(queries))
    }
    combined <- if (length(rows)) do.call(rbind, rows) else
        as.data.frame(stats::setNames(rep(list(character()), length(fields)), fields), stringsAsFactors = FALSE)
    rownames(combined) <- NULL
    list(rows = combined, complete = is.null(failed), release = release, pages = pages, queries = length(queries),
        failed = failed)
}

# --- parsing -----------------------------------------------------------------------------------------------------------

#' The `;`-separated slots of a name cell (one slot per gene of an entry), trimmed, empty slots kept
#' @noRd
trxUniprotSlots <- function(cell) trimws(strsplit(paste0(cell, ";"), ";", fixed = TRUE)[[1L]])

#' The names of one slot (split at commas and white space)
#' @noRd
trxUniprotNames <- function(slot) {
    names <- strsplit(slot, "[,[:space:]]+")[[1L]]
    names[nzchar(names)]
}

#' The rows of one entry that attribute it to an identifier: `primary` (the first primary gene name of the slot, lower
#' case; for a cross-reference match the entry's only primary name, or empty when it has none or several), `locus` (the
#' first ordered-locus name of the slot, lower case; empty for a cross-reference match or a gene without one), `token`
#' (lower case) and `kind` (`strong`: primary, ordered locus or ORF name; `weak`: synonym; `xref`: Ensembl or Entrez).
#' Two rows of one identifier belong to different genes when both carry a primary name and the names differ, or both
#' carry an ordered-locus name and the names differ; an empty value joins.
#' @return The data frame `accession`, `primary`, `locus`, `token`, `kind`.
#' @noRd
trxUniprotEntryRows <- function(entries, id_type) {
    long <- vector("list", nrow(entries))
    for (r in seq_len(nrow(entries))) {
        slots <- list(primary = trxUniprotSlots(entries$gene_primary[[r]]), synonym = trxUniprotSlots(entries$gene_synonym[[r]]),
            oln = trxUniprotSlots(entries$gene_oln[[r]]), orf = trxUniprotSlots(entries$gene_orf[[r]]))
        n <- max(lengths(slots))
        slots <- lapply(slots, function(x) c(x, rep("", n - length(x))))
        primary <- vapply(seq_len(n), function(i) {
            names <- trxUniprotNames(slots$primary[[i]])
            if (length(names)) tolower(names[[1L]]) else ""
        }, "")
        locus <- vapply(seq_len(n), function(i) {
            names <- trxUniprotNames(slots$oln[[i]])
            if (length(names)) tolower(names[[1L]]) else ""
        }, "")
        strong <- lapply(seq_len(n), function(i) tolower(c(trxUniprotNames(slots$primary[[i]]),
            trxUniprotNames(slots$oln[[i]]), trxUniprotNames(slots$orf[[i]]))))
        weak <- lapply(seq_len(n), function(i) tolower(trxUniprotNames(slots$synonym[[i]])))
        if (identical(id_type, "gene_exact")) {
            token <- as.character(c(unlist(strong, use.names = FALSE), unlist(weak, use.names = FALSE)))
            long[[r]] <- data.frame(accession = rep(entries$accession[[r]], length(token)),
                primary = as.character(c(rep(primary, lengths(strong)), rep(primary, lengths(weak)))),
                locus = as.character(c(rep(locus, lengths(strong)), rep(locus, lengths(weak)))), token = token,
                kind = c(rep("strong", sum(lengths(strong))), rep("weak", sum(lengths(weak)))), stringsAsFactors = FALSE)
        } else {
            tokens <- if (identical(id_type, "ensembl")) {
                tolower(regmatches(entries$xref_ensembl_full[[r]], gregexpr("ENS[A-Z]*G[0-9]{11}",
                    entries$xref_ensembl_full[[r]]))[[1L]])
            } else {
                regmatches(entries$xref_geneid[[r]], gregexpr("[0-9]+", entries$xref_geneid[[r]]))[[1L]]
            }
            # a cross-reference names one gene, the entry may hold several: an entry with more than one primary name
            # joins like an entry without one (its identity is unknown); with one name, that name is the identity
            names_of_entry <- unique(primary[nzchar(primary)])
            entry_primary <- if (length(names_of_entry) == 1L) names_of_entry else ""
            long[[r]] <- data.frame(accession = rep(entries$accession[[r]], length(tokens)),
                primary = rep(entry_primary, length(tokens)), locus = rep("", length(tokens)),
                token = as.character(tokens),
                kind = rep("xref", length(tokens)), stringsAsFactors = FALSE)
        }
    }
    if (length(long)) do.call(rbind, long) else
        data.frame(accession = character(), primary = character(), locus = character(), token = character(),
            kind = character(), stringsAsFactors = FALSE)
}

#' The highest-expression gene keeps a shared target (rule 6; also the reduction of KIT-432's other gene routes)
#'
#' Genes are taken in descending `logcpm` (ties by gene id in the C locale; missing values last). A gene is kept when
#' none of its targets is held by a gene kept before; otherwise it is reduced entirely, with the id of the gene that
#' holds its first shared target. Never by p-value, fold change, sign or input order.
#' @param pairs Data frame `gene`, `target`.
#' @param logcpm Named numeric vector (names = gene ids).
#' @return `list(kept, reduced)`: the kept gene ids (C-locale order) and a data frame `gene`, `kept_gene`.
#' @noRd
trxReduceSharedTargets <- function(pairs, logcpm) {
    pairs <- unique(data.frame(gene = as.character(pairs$gene), target = as.character(pairs$target),
        stringsAsFactors = FALSE))
    genes <- unique(pairs$gene)
    expression <- unname(logcpm[genes])
    order_of <- order(-expression, genes, method = "radix")
    by_gene <- split(pairs$target, factor(pairs$gene, levels = genes))
    owner <- new.env(parent = emptyenv())
    kept <- character()
    reduced_gene <- character()
    reduced_to <- character()
    for (gene in genes[order_of]) {
        targets <- sort(unique(by_gene[[gene]]), method = "radix")
        taken <- targets[vapply(targets, exists, NA, envir = owner, inherits = FALSE)]
        if (length(taken)) {
            reduced_gene <- c(reduced_gene, gene)
            reduced_to <- c(reduced_to, get(taken[[1L]], envir = owner, inherits = FALSE))
        } else {
            kept <- c(kept, gene)
            for (target in targets) assign(target, gene, envir = owner)
        }
    }
    list(kept = sort(kept, method = "radix"),
        reduced = data.frame(gene = reduced_gene, kept_gene = reduced_to, stringsAsFactors = FALSE))
}

#' Match the answer's entries to the queried identifiers (rules 2 to 7)
#' @param entries The answer's rows (`TRX_UNIPROT_GENE_FIELDS` columns).
#' @param ids The queried identifiers.
#' @param id_type A value of `trxEnrichmentIdType()`.
#' @param taxon The exact organism.
#' @param logcpm Named numeric vector (names = ids).
#' @return `list(gene_go, status, counts)`: `gene_go` (data frame `Entry`, `go_id` joined by "; ", `Reviewed`) for the
#'   kept genes; `status` (`gene`, `status` one of `matched`, `ambiguous`, `reduced`, `unmatched`, `kept_gene`,
#'   `entries`); `counts` (counts only, no identifiers).
#' @noRd
trxUniprotMatchEntries <- function(entries, ids, id_type, taxon, logcpm) {
    ids <- unique(trimws(as.character(ids)))
    ids <- ids[!is.na(ids) & nzchar(ids)]
    entries <- entries[!duplicated(entries$accession), , drop = FALSE]
    in_organism <- entries$organism_id == as.character(taxon)
    discarded_organism <- sum(!in_organism)
    entries <- entries[in_organism, , drop = FALSE]
    long <- trxUniprotEntryRows(entries, id_type)
    by_token <- split(seq_len(nrow(long)), long$token)
    token_of <- switch(id_type, gene_exact = tolower(ids), ensembl = tolower(sub("\\.[0-9]+$", "", ids)), geneid = ids)
    go_of <- stats::setNames(lapply(entries$go_id, function(cell) regmatches(cell, gregexpr("GO:[0-9]{7}", cell))[[1L]]),
        entries$accession)
    reviewed_of <- stats::setNames(entries$reviewed == "reviewed", entries$accession)
    status <- rep("unmatched", length(ids))
    hits_of <- vector("list", length(ids))
    for (i in seq_along(ids)) {
        index <- by_token[[token_of[[i]]]]
        if (is.null(index)) next
        hits <- long[index, , drop = FALSE]
        if (any(hits$kind == "strong")) hits <- hits[hits$kind == "strong", , drop = FALSE]
        hits_of[[i]] <- hits
        different <- length(unique(hits$primary[nzchar(hits$primary)])) > 1L ||
            length(unique(hits$locus[nzchar(hits$locus)])) > 1L
        status[[i]] <- if (different) "ambiguous" else "matched"
    }
    used <- unique(unlist(lapply(hits_of, function(hits) hits$accession), use.names = FALSE))
    matched <- which(status == "matched")
    pairs <- if (length(matched)) {
        do.call(rbind, lapply(matched, function(i) data.frame(gene = ids[[i]],
            target = unique(hits_of[[i]]$accession), stringsAsFactors = FALSE)))
    } else data.frame(gene = character(), target = character(), stringsAsFactors = FALSE)
    reduction <- trxReduceSharedTargets(pairs, logcpm)
    kept_gene <- rep(NA_character_, length(ids))
    reduced_index <- match(reduction$reduced$gene, ids)
    status[reduced_index] <- "reduced"
    kept_gene[reduced_index] <- reduction$reduced$kept_gene
    entry_count <- vapply(seq_along(ids), function(i) {
        if (!status[[i]] %in% c("matched", "reduced", "ambiguous")) 0L else length(unique(hits_of[[i]]$accession))
    }, 1L)
    kept <- which(status == "matched")
    gene_go <- data.frame(Entry = ids[kept], go_id = vapply(kept, function(i) {
        accessions <- unique(hits_of[[i]]$accession)
        paste(sort(unique(unlist(go_of[accessions], use.names = FALSE)), method = "radix"), collapse = "; ")
    }, ""), Reviewed = vapply(kept, function(i) {
        if (any(reviewed_of[unique(hits_of[[i]]$accession)])) "reviewed" else "unreviewed"
    }, ""), stringsAsFactors = FALSE)
    counts <- list(ids = length(ids), matched = length(kept), ambiguous = sum(status == "ambiguous"),
        reduced = sum(status == "reduced"), unmatched = sum(status == "unmatched"), entries_in_organism = nrow(entries),
        discarded_organism = discarded_organism, discarded_unattributed = nrow(entries) - length(used))
    list(gene_go = gene_go, status = data.frame(gene = ids, status = status, kept_gene = kept_gene,
        entries = entry_count, stringsAsFactors = FALSE), counts = counts)
}

#' Refuse an incomplete UniProt answer: an error of its own class (the warning class of the proteomics route keeps its
#' meaning) that carries the outcome fields `uniprotOutcomeFromCondition()` reads, with the reused UniProt sentence
#' (DRAFT) and the statement that no enrichment was run.
#' @param answer The client hook's answer (`failed`: `query`, `page`, `status`, optionally `reason`, `detail`).
#' @noRd
trxEnrichmentUniprotRefuse <- function(answer) {
    failed <- answer$failed
    total <- as.integer(answer$queries %||% 1L)
    not_sent <- max(0L, total - as.integer(failed$query %||% total))
    status <- failed$status
    outcome <- list(reason = failed$reason %||% "request_failed", detail = failed$detail %||% NA_character_,
        requests_total = total, requests_failed = 1L + not_sent, requests_not_sent = not_sent,
        statuses = if (length(status) && !is.na(status)) as.integer(status) else integer())
    sentence <- uniprotAnnotationSentence(outcome)
    rlang::abort(paste(sentence, "No enrichment was run."),
        class = c("trx_enrichment_uniprot_incomplete", "prot_annotation_uniprot_refused"),
        reason = outcome$reason, detail = outcome$detail, requests_total = outcome$requests_total,
        requests_failed = outcome$requests_failed, requests_not_sent = outcome$requests_not_sent,
        statuses = outcome$statuses, pages = answer$pages, failed = failed)
}

#' The S-uniprot annotation of a transcriptomics gene table: query, page through, match, reduce
#'
#' Refuses an incomplete answer (a failed page) with class `trx_enrichment_uniprot_incomplete` and returns nothing: no
#' partial table is used. A zero-hit answer is not an error (`counts$matched` is 0; the caller refuses with its own
#' sentence).
#' @param de The gene table: one row per gene with the id column and `logcpm_column`.
#' @param id_column The declared gene id column.
#' @param taxon The exact organism's NCBI taxonomy id.
#' @param logcpm_column The edgeR logCPM column (contrast-independent, used only to keep one gene per shared entry).
#' @param fetch The client hook (`trxEnrichmentUniprotFetch` or KIT-433's client).
#' @param chunk_size Identifiers per query.
#' @param progress NULL or `function(done, total)`.
#' @return `list(gene_go, status, counts, summary, id_type, release, pages, queries)`: `summary` holds counts only (the
#'   query, page and id-type rule; never identifiers).
#' @noRd
trxEnrichmentUniprotAnnotations <- function(de, id_column, taxon, logcpm_column = "logCPM",
                                            fetch = trxEnrichmentUniprotFetch, chunk_size = 50L, progress = NULL) {
    if (!all(c(id_column, logcpm_column) %in% names(de))) {
        stop("the gene table needs the columns ", id_column, " and ", logcpm_column)
    }
    ids <- trimws(as.character(de[[id_column]]))
    keep <- !is.na(ids) & nzchar(ids)
    ids <- ids[keep]
    expression <- suppressWarnings(as.numeric(de[[logcpm_column]][keep]))
    logcpm <- vapply(split(expression, factor(ids, levels = unique(ids))), function(x) {
        if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
    }, 1.0)
    id_type <- trxEnrichmentIdType(ids)
    queries <- trxEnrichmentUniprotQueries(ids, id_type, taxon, chunk_size)
    answer <- fetch(queries, TRX_UNIPROT_GENE_FIELDS, progress)
    if (!isTRUE(answer$complete)) trxEnrichmentUniprotRefuse(answer)
    matched <- trxUniprotMatchEntries(answer$rows, ids, id_type, taxon, logcpm)
    matched$id_type <- id_type
    matched$release <- answer$release
    matched$pages <- answer$pages
    matched$queries <- answer$queries
    matched$summary <- c(matched$counts, list(id_type = id_type, queries = answer$queries, pages = answer$pages,
        release = answer$release))
    matched
}

# --- assembly ----------------------------------------------------------------------------------------------------------

#' The annotation table and the mapping table of a gene-to-GO table (rule of the kernel: tested genes without a
#' term leave the lists and the background)
#'
#' The annotation table is in the shape `buildUniprotGoGeneSets()` reads (aspect columns absent from the data are NA).
#' The counts are those of the kernel: `annotated` is the tested genes in the term table after GO.db filtering,
#' propagation and aspect-root removal (`enrichmentGoTestable()$universe`), `unannotated` the other tested genes.
#' @param gene_go Data frame `Entry` (the gene id), `go_id` (GO ids separated by `;`) and optionally `Reviewed`.
#' @param tested_ids The tested genes' ids.
#' @param status NULL or the `status` table of `trxUniprotMatchEntries()` (`gene`, `status`).
#' @return `list(annotations, sets, mapping, mapping_sha256, counts, go_ids_not_in_go_db)`: `mapping` has `gene`,
#'   `status`, `entries`, `kept_gene` (NA without a status table), `annotated` ("yes"/"no") and `go_count` (distinct
#'   direct GO ids GO.db holds), sorted by gene (C locale).
#' @noRd
trxEnrichmentAnnotationTable <- function(gene_go, tested_ids, status = NULL) {
    tested <- as.character(tested_ids)
    tested <- sort(unique(tested[!is.na(tested) & nzchar(tested)]), method = "radix")
    tokenised <- enrichmentGoTokenPairs(as.character(gene_go$Entry), as.character(gene_go$go_id))
    long <- tokenised$long[grepl(ENRICHMENT_GO_ID_PATTERN, tokenised$long$go_id) & nzchar(tokenised$long$Entry), ,
        drop = FALSE]
    pairs <- enrichmentSortedPairs(long$Entry, long$go_id)
    lost <- goIdsNotInGoDb(pairs$go_id)
    reviewed <- if ("Reviewed" %in% names(gene_go)) stats::setNames(as.character(gene_go$Reviewed), gene_go$Entry)
    annotations <- enrichmentGoAnnotationShape(pairs, reviewed)
    sets <- if (any(pairs$go_id %in% names(goDbTermAspects()))) buildUniprotGoGeneSets(annotations, goPropagationShipped)
    annotated <- if (is.null(sets)) character() else intersect(tested, unique(as.character(sets$term2gene$Entry)))
    universe <- if (is.null(sets)) 0L else enrichmentGoTestable(sets$term2gene, tested)$universe
    known <- pairs[pairs$go_id %in% names(goDbTermAspects()), , drop = FALSE]
    go_table <- table(known$Entry)
    go_count <- stats::setNames(as.integer(go_table), names(go_table))
    source <- if (is.null(status)) ifelse(tested %in% gene_go$Entry, "matched", "unmatched") else {
        found <- status$status[match(tested, status$gene)]
        ifelse(is.na(found), "unmatched", found)
    }
    from_status <- function(column, empty) {
        if (is.null(status) || !column %in% names(status)) rep(empty, length(tested)) else status[[column]][match(tested, status$gene)]
    }
    mapping <- data.frame(gene = tested, status = source, entries = as.integer(from_status("entries", NA_integer_)),
        kept_gene = as.character(from_status("kept_gene", NA_character_)), annotated = ifelse(tested %in% annotated, "yes", "no"),
        go_count = ifelse(tested %in% names(go_count), unname(go_count[tested]), 0L), stringsAsFactors = FALSE)
    rownames(mapping) <- NULL
    list(annotations = annotations, sets = sets, mapping = mapping,
        mapping_sha256 = canonicalReferenceMappingSha256(mapping, order_by = "gene"),
        counts = list(tested = length(tested), annotated = length(annotated), unannotated = length(tested) - length(annotated),
            universe = as.integer(universe)),
        go_ids_not_in_go_db = lost)
}

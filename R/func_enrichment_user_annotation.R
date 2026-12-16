# KIT-432 Part 2 (S-user, owner answer Q5): the user-supplied annotation table for the clusterProfiler enrichment route.
# One reader shared by the proteomics and the transcriptomics Enrichment tabs. A comma- or tab-delimited text file with a
# header, one identifier column and one Gene Ontology column; its pairs replace the UniProt lookup for the run. Pure
# functions: the file in, the canonical pair table, its SHA-256, the counts and the annotation table in the shape
# `buildUniprotGoGeneSets()` reads out. No wiring, control or record role here (they wait for KIT-418).

#' The pattern of a Gene Ontology identifier (`GO:` and seven digits, upper case after normalisation)
#' @noRd
ENRICHMENT_GO_ID_PATTERN <- "^GO:[0-9]{7}$"

#' Term types other than Gene Ontology that the reader names when it refuses a file (KEGG, enzyme, InterPro, Pfam, COG,
#' Reactome identifiers)
#' @noRd
ENRICHMENT_OTHER_TERM_PATTERN <- paste0("^(KEGG:|KO:|MAP[0-9]|EC:|IPR[0-9]|PF[0-9]|COG[0-9]|R-[A-Z]{3}-[0-9]|K[0-9]{5}$)")

#' The sentences of the user-table refusals (DRAFT: the owner sets the final wording)
#' @noRd
enrichmentUserAnnotationTexts <- function() {
    c(unusable = paste("The annotation file could not be used: it needs one column of identifiers and one column of",
            "Gene Ontology terms (for example GO:0006955)."),
        no_valid_pair = "The annotation file contains no valid Gene Ontology term.",
        not_go = "Only Gene Ontology terms can be used in this version.",
        no_id_match = paste("None of the identifiers in the annotation file match the genes (proteins) in your data.",
            "Identifiers must match exactly, including capital letters and version numbers."))
}

#' Refuse a user annotation file with a classed condition
#' @param reason One of the names of `enrichmentUserAnnotationTexts()`.
#' @param message The sentence.
#' @param ... Further fields of the condition.
#' @noRd
enrichmentUserAnnotationRefuse <- function(reason, message = enrichmentUserAnnotationTexts()[[reason]], ...) {
    rlang::abort(message, class = c(paste0("enrichment_user_annotation_", reason), "enrichment_user_annotation_refused"),
        reason = reason, ...)
}

#' Read the delimited text of a user annotation file as text columns
#'
#' The delimiter is sniffed from the first line (a tab when it holds one, else a comma); every column is read as
#' character, no value is turned into NA, a byte order mark in the first header is removed.
#' @param path The file.
#' @return A data frame of character columns.
#' @noRd
enrichmentUserAnnotationTable <- function(path) {
    first <- tryCatch(readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8"), error = function(e) character())
    if (!length(first) || !nzchar(trimws(first))) enrichmentUserAnnotationRefuse("unusable")
    delim <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
    table <- tryCatch(as.data.frame(vroom::vroom(path, delim = delim, col_types = vroom::cols(.default = "c"),
        na = character(), trim_ws = TRUE, progress = FALSE, altrep = FALSE, show_col_types = FALSE,
        .name_repair = "minimal"), stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (is.null(table) || ncol(table) < 2L) enrichmentUserAnnotationRefuse("unusable")
    names(table)[[1L]] <- sub("^\uFEFF", "", names(table)[[1L]])
    if (anyNA(names(table)) || any(!nzchar(trimws(names(table))))) enrichmentUserAnnotationRefuse("unusable")
    table[] <- lapply(table, function(column) trimws(as.character(column)))
    table
}

#' The id and GO column of a user annotation file: the given names, else the first column and the first other column
#' whose name contains "GO" (any case)
#' @noRd
enrichmentUserAnnotationColumns <- function(table, id_column = NULL, go_column = NULL) {
    columns <- names(table)
    id_column <- id_column %||% columns[[1L]]
    if (!id_column %in% columns) enrichmentUserAnnotationRefuse("unusable")
    go_column <- go_column %||% {
        candidates <- setdiff(columns[grepl("go", columns, ignore.case = TRUE)], id_column)
        if (length(candidates)) candidates[[1L]] else NA_character_
    }
    if (is.na(go_column) || !go_column %in% columns || identical(go_column, id_column)) {
        enrichmentUserAnnotationRefuse("unusable")
    }
    c(id = id_column, go = go_column)
}

#' The (id, GO token) rows of a table's id and GO cells: each cell is split at `;`, `,`, `|` and white space and the
#' tokens are upper-cased (not yet validated)
#' @param ids,cells Character vectors of the same length.
#' @return `list(long, sizes)`: the data frame `Entry`, `go_id` and the number of tokens of each cell.
#' @noRd
enrichmentGoTokenPairs <- function(ids, cells) {
    tokens <- lapply(strsplit(cells, "[;,|[:space:]]+"), function(x) toupper(x[nzchar(x)]))
    sizes <- lengths(tokens)
    long <- data.frame(Entry = as.character(rep(ids, sizes)), go_id = as.character(unlist(tokens, use.names = FALSE)),
        stringsAsFactors = FALSE)
    list(long = long, sizes = sizes)
}

#' Distinct (id, GO id) pairs sorted by id then GO id in the C locale
#' @noRd
enrichmentSortedPairs <- function(id, go_id) {
    pairs <- unique(data.frame(Entry = as.character(id), go_id = as.character(go_id), stringsAsFactors = FALSE))
    pairs <- pairs[order(pairs$Entry, pairs$go_id, method = "radix"), , drop = FALSE]
    rownames(pairs) <- NULL
    pairs
}

#' SHA-256 of the canonical pair table (sorted by id then GO id, de-duplicated; independent of the row order of the file)
#' @param pairs A data frame `Entry`, `go_id`.
#' @return One string.
#' @noRd
enrichmentCanonicalPairsSha256 <- function(pairs) {
    canonicalReferenceMappingSha256(enrichmentSortedPairs(pairs$Entry, pairs$go_id), order_by = NULL)
}

#' The annotation table in the shape `buildUniprotGoGeneSets()` reads
#'
#' `Entry` is the gene (protein) identifier, the key of the gene sets. GO ids are split into the three aspects by
#' `uniprotGoIdToTerm()`; an aspect with no annotation is added as NA so a table with one aspect does not error. A
#' `Reviewed` column is kept when `reviewed` is given.
#' @param pairs Data frame `Entry`, `go_id` (one GO id per row).
#' @param reviewed Optional named character vector (gene to "reviewed" or "unreviewed").
#' @return A data frame `Entry`, [`Reviewed`], `go_term_*` and `go_id_*` for the three aspects.
#' @noRd
enrichmentGoAnnotationShape <- function(pairs, reviewed = NULL) {
    pairs <- enrichmentSortedPairs(pairs$Entry, pairs$go_id)
    entries <- unique(pairs$Entry)
    known <- pairs$go_id %in% names(goDbTermAspects())
    aspects <- c("go_biological_process", "go_molecular_function", "go_cellular_compartment")
    if (any(known)) {
        by_entry <- split(pairs$go_id[known], factor(pairs$Entry[known], levels = unique(pairs$Entry[known])))
        raw <- data.frame(Entry = names(by_entry), Gene.Ontology.IDs = vapply(by_entry, paste, "", collapse = "; "),
            stringsAsFactors = FALSE)
        shaped <- as.data.frame(uniprotGoIdToTerm(raw, uniprot_id_column = Entry, go_id_column = Gene.Ontology.IDs,
            sep = "; "),
            stringsAsFactors = FALSE)
    } else {
        shaped <- data.frame(Entry = character(), stringsAsFactors = FALSE)
    }
    for (aspect in aspects) {
        for (prefix in c("go_id_", "go_term_")) {
            name <- paste0(prefix, aspect)
            if (!name %in% names(shaped)) shaped[[name]] <- rep(NA_character_, nrow(shaped))
        }
    }
    missing <- setdiff(entries, shaped$Entry)
    if (length(missing)) {
        filler <- as.data.frame(stats::setNames(lapply(setdiff(names(shaped), "Entry"), function(name)
            rep(NA_character_, length(missing))), setdiff(names(shaped), "Entry")), stringsAsFactors = FALSE)
        shaped <- rbind(shaped, cbind(data.frame(Entry = missing, stringsAsFactors = FALSE), filler)[, names(shaped),
            drop = FALSE])
    }
    shaped <- shaped[order(shaped$Entry, method = "radix"), , drop = FALSE]
    if (!is.null(reviewed)) shaped$Reviewed <- unname(reviewed[shaped$Entry])
    shaped <- shaped[, c("Entry", if (!is.null(reviewed)) "Reviewed", setdiff(names(shaped), c("Entry", "Reviewed"))),
        drop = FALSE]
    rownames(shaped) <- NULL
    shaped
}

#' How many of a table's ids would match the data's ids under looser rules (for the refusal text)
#' @return `list(exact, case_only, version_only, relaxed)`: distinct table ids matching exactly; matching only when
#'   capital letters are ignored; matching only after a `.n` suffix is removed from both sides; matching under both.
#' @noRd
enrichmentUserAnnotationIdMatch <- function(table_ids, data_ids) {
    table_ids <- unique(table_ids)
    data_ids <- unique(as.character(data_ids))
    strip <- function(x) sub("\\.[0-9]+$", "", x)
    exact <- table_ids %in% data_ids
    case <- !exact & toupper(table_ids) %in% toupper(data_ids)
    version <- !exact & !case & strip(table_ids) %in% strip(data_ids)
    relaxed <- !exact & toupper(strip(table_ids)) %in% toupper(strip(data_ids))
    list(exact = sum(exact), case_only = sum(case), version_only = sum(version), relaxed = sum(relaxed))
}

#' Read a user-supplied annotation file (S-user)
#'
#' A comma- or tab-delimited text file with a header. The id column and the GO column are chosen by name (defaults: the
#' first column; the first other column whose name contains "GO"). One GO id per row, or several in one cell separated
#' by `;`, `,`, `|` or white space. A GO id is `GO:` and seven digits (any case, trimmed, upper-cased); empty cells,
#' malformed values and rows without an identifier are dropped and counted. Identifiers are matched to the data exactly
#' (trimmed, case-sensitive, no version suffix stripped).
#' @param path The file.
#' @param id_column,go_column Column names, or NULL for the defaults.
#' @param data_ids The identifiers of the data (the analysis' id column), or NULL to skip the matching refusal.
#' @return A list: `pairs` (the canonical pair table `Entry`, `go_id`, sorted, distinct), `sha256` (of that table),
#'   `annotations` (the table in the shape `buildUniprotGoGeneSets()` reads), `counts` (`rows_read`, `pairs_read`,
#'   `valid_pairs`, `duplicate_pairs`, `dropped`, `dropped_empty`, `dropped_malformed`, `dropped_no_id`, `distinct_ids`,
#'   `distinct_go_ids`, `ids_matched`), `go_ids_not_in_go_db` (from `goIdsNotInGoDb()`), `columns` and `id_match`.
#'   Refusals are conditions of class `enrichment_user_annotation_refused` and one of `..._unusable`,
#'   `..._no_valid_pair`, `..._not_go`, `..._no_id_match` (DRAFT sentences, `enrichmentUserAnnotationTexts()`).
#' @noRd
readEnrichmentUserAnnotation <- function(path, id_column = NULL, go_column = NULL, data_ids = NULL) {
    table <- enrichmentUserAnnotationTable(path)
    columns <- enrichmentUserAnnotationColumns(table, id_column, go_column)
    ids <- table[[columns[["id"]]]]
    cells <- table[[columns[["go"]]]]
    blank_row <- Reduce(`&`, lapply(table, function(column) !nzchar(column)))
    ids <- ids[!blank_row]
    cells <- cells[!blank_row]
    tokenised <- enrichmentGoTokenPairs(ids, cells)
    long <- tokenised$long
    sizes <- tokenised$sizes
    valid <- grepl(ENRICHMENT_GO_ID_PATTERN, long$go_id)
    has_id <- nzchar(long$Entry)
    pairs_read <- long[valid & has_id, , drop = FALSE]
    if (!nrow(pairs_read)) {
        other <- long$go_id[!valid & grepl(ENRICHMENT_OTHER_TERM_PATTERN, long$go_id)]
        if (length(other)) enrichmentUserAnnotationRefuse("not_go") else enrichmentUserAnnotationRefuse("no_valid_pair")
    }
    pairs <- enrichmentSortedPairs(pairs_read$Entry, pairs_read$go_id)
    id_match <- enrichmentUserAnnotationIdMatch(pairs$Entry, data_ids %||% pairs$Entry)
    if (!is.null(data_ids) && id_match$exact == 0L) {
        text <- enrichmentUserAnnotationTexts()[["no_id_match"]]
        if (id_match$relaxed > 0L) {
            text <- paste(text, sprintf("%d identifiers would match if capital letters or version numbers were ignored.",
                id_match$relaxed))
        }
        enrichmentUserAnnotationRefuse("no_id_match", text, id_match = id_match)
    }
    counts <- list(rows_read = length(ids), pairs_read = nrow(pairs_read), valid_pairs = nrow(pairs),
        duplicate_pairs = nrow(pairs_read) - nrow(pairs), dropped_empty = sum(sizes == 0L),
        dropped_malformed = sum(!valid), dropped_no_id = sum(!has_id & valid),
        distinct_ids = length(unique(pairs$Entry)), distinct_go_ids = length(unique(pairs$go_id)),
        ids_matched = if (is.null(data_ids)) NA_integer_ else id_match$exact)
    counts$dropped <- counts$dropped_empty + counts$dropped_malformed + counts$dropped_no_id
    list(pairs = pairs, sha256 = enrichmentCanonicalPairsSha256(pairs), annotations = enrichmentGoAnnotationShape(pairs),
        counts = counts, go_ids_not_in_go_db = goIdsNotInGoDb(pairs$go_id), columns = columns, id_match = id_match)
}

# KIT-432 Part 2, test 11: the identifier classifier, the UniProt gene-query builder, the client hook with its paging, and
# the parser of the gene-level (S-uniprot) route, on recorded fixtures. No service is called: the fixtures in
# tests/testdata/trx-enrichment are UniProt REST answers recorded on 2026-12-17 (release 2026_04; README.md there), and
# the requests go to a test double of `httr2::req_perform`. Rows built by `k432Entry()` are synthetic, in the same
# column shape as the recorded answers (labelled where used).

k432Fixture <- function(name) testthat::test_path("..", "testdata", "trx-enrichment", name)

k432FixtureText <- function(name) paste0(paste(readLines(k432Fixture(name), warn = FALSE), collapse = "\n"), "\n")

k432Rows <- function(name) trxUniprotParsePage(k432FixtureText(name), TRX_UNIPROT_GENE_FIELDS)

k432Response <- function(text, link = NULL, status = 200L) {
    headers <- list(`content-type` = "text/plain", `x-uniprot-release` = "2026_04")
    if (!is.null(link)) headers$link <- link
    httr2::response(status_code = status, url = "https://rest.uniprot.org/uniprotkb/search", headers = headers,
        body = charToRaw(text))
}

#' A fetch double that returns one recorded table as a complete answer
k432FetchOf <- function(rows) {
    force(rows)
    function(queries, fields, progress) list(rows = rows, complete = TRUE, release = "2026_04", pages = 1L,
        queries = length(queries), failed = NULL)
}

#' One synthetic entry row in the answer's column shape
k432Entry <- function(accession, primary = "", synonym = "", oln = "", orf = "", go = "", reviewed = "reviewed",
                      organism = "559292", ensembl = "", geneid = "") {
    data.frame(accession = accession, reviewed = reviewed, organism_id = organism, gene_primary = primary,
        gene_synonym = synonym, gene_oln = oln, gene_orf = orf, go_id = go, xref_ensembl_full = ensembl,
        xref_geneid = geneid, stringsAsFactors = FALSE)
}

k432Match <- function(entries, ids, logcpm = NULL, id_type = "gene_exact", taxon = "559292") {
    if (is.null(logcpm)) logcpm <- stats::setNames(rep(1, length(ids)), ids)
    trxUniprotMatchEntries(entries, ids, id_type, taxon, logcpm)
}

k432Status <- function(matched, gene) matched$status$status[matched$status$gene == gene]

# --- the identifier classifier ------------------------------------------------------------------------------------------

test_that("KIT-432 T11: the id type is decided from the whole declared column", {
    expect_identical(trxEnrichmentIdType(c("7157", "1", "10")), "geneid")
    expect_identical(trxEnrichmentIdType(c("ENSG00000141510.20", "ENSG00000000003", "ENSMUSG00000059552")), "ensembl")
    # Ensembl Genomes ids, symbols, locus tags and a mixed column go to gene_exact
    expect_identical(trxEnrichmentIdType(c("AT1G01010", "AT1G01020")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c("FBgn0000008")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c("TP53", "BRCA1")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c("EW029_RS00005", "SAOUHSC_00001")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c("ENSG00000141510", "TP53")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c("7157", "TP53")), "gene_exact")
    expect_identical(trxEnrichmentIdType(c(NA, "", "7157")), "geneid")
})

# --- the query builder and the request fields ---------------------------------------------------------------------------

test_that("KIT-432 T11: queries use gene_exact or xref terms, the exact organism and chunks", {
    ids <- sprintf("GENE%03d", 1:120)
    queries <- trxEnrichmentUniprotQueries(ids, "gene_exact", "559292", chunk_size = 50L)
    expect_length(queries, 3L)
    expect_true(all(startsWith(queries, "(gene_exact:")))
    expect_true(all(endsWith(queries, ") AND organism_id:559292")))
    expect_identical(lengths(regmatches(queries, gregexpr(" OR ", queries))), c(49L, 49L, 19L))
    expect_match(queries[[1L]], "^\\(gene_exact:GENE001 OR gene_exact:GENE002 ", perl = TRUE)
    # Ensembl: the version suffix is stripped; Entrez: xref:geneid
    expect_identical(trxEnrichmentUniprotQueries(c("ENSG00000141510.20", "ENSG00000000003"), "ensembl", 9606),
        "(xref:ensembl-ENSG00000141510 OR xref:ensembl-ENSG00000000003) AND organism_id:9606")
    expect_identical(trxEnrichmentUniprotQueries(c("7157", "1"), "geneid", "9606"),
        "(xref:geneid-7157 OR xref:geneid-1) AND organism_id:9606")
    # an identifier with characters outside the plain set is quoted; a taxon that is not digits is refused
    expect_identical(trxEnrichmentUniprotQueries("a b", "gene_exact", "1"), "(gene_exact:\"a b\") AND organism_id:1")
    expect_error(trxEnrichmentUniprotQueries("a", "gene_exact", "9606 OR x"), "taxon")
})

test_that("KIT-432 T11: the gene query requests its own fields; the proteomics request is unchanged", {
    gene <- buildUniprotSearchRequest("gene_exact:A", size = 500L, fields = paste(TRX_UNIPROT_GENE_FIELDS, collapse = ","))
    query <- httr2::url_parse(gene$url)$query
    expect_identical(query$fields, paste(TRX_UNIPROT_GENE_FIELDS, collapse = ","))
    expect_true(all(c("xref_ensembl_full", "xref_geneid", "gene_primary", "gene_synonym", "gene_oln", "gene_orf") %in%
        TRX_UNIPROT_GENE_FIELDS))
    expect_identical(query$size, "500")
    proteomics <- httr2::url_parse(buildUniprotSearchRequest("accession:P1", size = 10L)$url)$query
    expect_identical(proteomics$fields,
        "accession,id,protein_name,gene_names,organism_name,length,go_id,reviewed,protein_existence,annotation_score")
    expect_identical(UNIPROT_SEARCH_FIELDS_DEFAULT, proteomics$fields)
})

# --- the client hook: paging ---------------------------------------------------------------------------------------------

test_that("KIT-432 T11: the hook follows the next page to the end (a recorded two-page answer)", {
    link <- trimws(paste(readLines(k432Fixture("uniprot-yeast_p1.link"), warn = FALSE), collapse = ""))
    seen <- character()
    perform <- function(request) {
        seen <<- c(seen, request$url)
        if (grepl("cursor=", request$url, fixed = TRUE)) k432Response(k432FixtureText("uniprot-yeast_p2.tsv")) else
            k432Response(k432FixtureText("uniprot-yeast_p1.tsv"), link = link)
    }
    answer <- trxEnrichmentUniprotFetch("(gene_exact:HHF1) AND organism_id:559292", perform = perform)
    expect_true(answer$complete)
    expect_identical(answer$pages, 2L)
    expect_length(seen, 2L)
    expect_identical(answer$rows$accession, c("P02309", "P34111"))
    expect_identical(names(answer$rows), TRX_UNIPROT_GENE_FIELDS)
    expect_identical(answer$release, "2026_04")
})

test_that("KIT-432 T11: a failed page makes the answer incomplete and the run refuses with the incomplete class", {
    link <- trimws(paste(readLines(k432Fixture("uniprot-yeast_p1.link"), warn = FALSE), collapse = ""))
    perform <- function(request) {
        if (grepl("cursor=", request$url, fixed = TRUE)) k432Response("", status = 503L) else
            k432Response(k432FixtureText("uniprot-yeast_p1.tsv"), link = link)
    }
    answer <- trxEnrichmentUniprotFetch("(gene_exact:HHF1) AND organism_id:559292", perform = perform)
    expect_false(answer$complete)
    expect_identical(answer$failed$page, 2L)
    expect_identical(answer$failed$status, 503L)
    de <- data.frame(gene = c("HHF1", "TFC3"), logCPM = c(5, 6), stringsAsFactors = FALSE)
    fetch <- function(queries, fields, progress) trxEnrichmentUniprotFetch(queries, fields, progress, perform = perform)
    expect_error(trxEnrichmentUniprotAnnotations(de, "gene", "559292", fetch = fetch),
        class = "prot_annotation_uniprot_incomplete")
    # a transport failure and a non-table answer are incomplete too
    broken <- trxEnrichmentUniprotFetch("q", perform = function(request) stop("no connection"))
    expect_false(broken$complete)
    garbage <- trxEnrichmentUniprotFetch("q", perform = function(request) k432Response("<html>error</html>"))
    expect_false(garbage$complete)
})

test_that("KIT-432 T11: a zero-hit answer is complete and distinct from a service error", {
    empty <- paste(c("Entry", "Reviewed", "Organism (ID)", "Gene Names (primary)", "Gene Names (synonym)",
        "Gene Names (ordered locus)", "Gene Names (ORF)", "Gene Ontology IDs", "Ensembl", "GeneID"), collapse = "\t")
    answer <- trxEnrichmentUniprotFetch("q", perform = function(request) k432Response(paste0(empty, "\n")))
    expect_true(answer$complete)
    expect_identical(nrow(answer$rows), 0L)
    de <- data.frame(gene = "ZZZ1", logCPM = 1, stringsAsFactors = FALSE)
    res <- trxEnrichmentUniprotAnnotations(de, "gene", "559292", fetch = k432FetchOf(answer$rows))
    expect_identical(res$counts$matched, 0L)
    expect_identical(res$counts$unmatched, 1L)
    expect_identical(nrow(res$gene_go), 0L)
})

# --- attribution on recorded answers -------------------------------------------------------------------------------------

test_that("KIT-432 T11: a recorded yeast answer attributes entries through the matched field and keeps one organism", {
    rows <- k432Rows("uniprot-yeast_p1.tsv")
    rows <- rbind(rows, k432Rows("uniprot-yeast_p2.tsv"))
    de <- data.frame(gene = c("TFC3", "YAL001C", "ZZZ1"), logCPM = c(6, 2, 3), stringsAsFactors = FALSE)
    res <- trxEnrichmentUniprotAnnotations(de, "gene", "559292", fetch = k432FetchOf(rows))
    # TFC3 (primary) and YAL001C (ordered locus) reach the same entry P34111: the higher logCPM keeps it
    expect_identical(res$id_type, "gene_exact")
    expect_identical(res$gene_go$Entry, "TFC3")
    expect_identical(k432Status(res, "YAL001C"), "reduced")
    expect_identical(res$status$kept_gene[res$status$gene == "YAL001C"], "TFC3")
    expect_identical(k432Status(res, "ZZZ1"), "unmatched")
    expect_identical(res$gene_go$Reviewed, "reviewed")
    expect_match(res$gene_go$go_id, "^GO:0000127; GO:0000995; ")
    # P02309 (HHF1; HHF2) was returned but no data gene named it: discarded as unattributed
    expect_identical(res$counts$discarded_unattributed, 1L)
    expect_identical(res$counts[c("ids", "matched", "ambiguous", "reduced", "unmatched")],
        list(ids = 3L, matched = 1L, ambiguous = 0L, reduced = 1L, unmatched = 1L))
})

test_that("KIT-432 T11 (C3, P432b-01): two data genes on one entry: the highest logCPM keeps it, whatever p, fold change or order say", {
    rows <- rbind(k432Rows("uniprot-yeast_p1.tsv"), k432Rows("uniprot-yeast_p2.tsv"))
    # HHF1 and HHF2 are one entry (P02309). HHF2 has the higher logCPM, the LARGER p-value, the SMALLER |fold change| and
    # the LATER row.
    de <- data.frame(gene = c("HHF1", "HHF2", "TFC3"), logFC = c(2, 0.5, 1), PValue = c(0.001, 0.4, 0.01),
        logCPM = c(5, 8, 6), stringsAsFactors = FALSE)
    run <- function(table) {
        res <- trxEnrichmentUniprotAnnotations(table, "gene", "559292", fetch = k432FetchOf(rows))
        out <- res$status[order(res$status$gene, method = "radix"), c("gene", "status", "kept_gene")]
        rownames(out) <- NULL
        out
    }
    base <- run(de)
    expect_identical(base$status, c("reduced", "matched", "matched"))
    expect_identical(base$kept_gene, c("HHF2", NA, NA))
    # reversing each property in turn leaves the result unchanged
    swapped_p <- de
    swapped_p$PValue <- c(0.4, 0.001, 0.01)
    expect_identical(run(swapped_p), base)
    swapped_fc <- de
    swapped_fc$logFC <- c(0.5, 2, 1)
    expect_identical(run(swapped_fc), base)
    expect_identical(run(de[rev(seq_len(nrow(de))), , drop = FALSE]), base)
    # equal logCPM: ties by gene id in the C locale
    tied <- de
    tied$logCPM <- c(7, 7, 6)
    expect_identical(run(tied)$kept_gene, c(NA, "HHF1", NA))
    # the other gene of the entry carries no annotation
    res <- trxEnrichmentUniprotAnnotations(de, "gene", "559292", fetch = k432FetchOf(rows))
    expect_false("HHF1" %in% res$gene_go$Entry)
    expect_true(all(c("HHF2", "TFC3") %in% res$gene_go$Entry))
})

test_that("KIT-432 T11 (C3): the reduction orders by logCPM and then by id in the C locale; a losing gene leaves entirely (S4)", {
    pairs <- data.frame(gene = c("b", "B"), target = c("E1", "E1"), stringsAsFactors = FALSE)
    tie <- trxReduceSharedTargets(pairs, c(b = 3, B = 3))
    expect_identical(tie$kept, "B")
    expect_identical(tie$reduced$gene, "b")
    expect_identical(tie$reduced$kept_gene, "B")
    # S4: gene A (lower logCPM) on entries E1 and E2, gene B on E2; B keeps E2 and A leaves with E1 as well
    s4 <- trxReduceSharedTargets(data.frame(gene = c("A", "A", "B"), target = c("E1", "E2", "E2"),
        stringsAsFactors = FALSE), c(A = 1, B = 2))
    expect_identical(s4$kept, "B")
    expect_identical(s4$reduced$gene, "A")
    expect_identical(s4$reduced$kept_gene, "B")
    # and the other way round A keeps both
    s4b <- trxReduceSharedTargets(data.frame(gene = c("A", "A", "B"), target = c("E1", "E2", "E2"),
        stringsAsFactors = FALSE), c(A = 2, B = 1))
    expect_identical(s4b$kept, "A")
    expect_identical(s4b$reduced$gene, "B")
    # no shared target: nothing is reduced
    none <- trxReduceSharedTargets(data.frame(gene = c("A", "B"), target = c("E1", "E2"), stringsAsFactors = FALSE),
        c(A = 1, B = 1))
    expect_identical(none$kept, c("A", "B"))
    expect_identical(nrow(none$reduced), 0L)
    # a missing logCPM sorts last
    na_case <- trxReduceSharedTargets(data.frame(gene = c("A", "B"), target = c("E1", "E1"), stringsAsFactors = FALSE),
        c(A = NA_real_, B = 0.1))
    expect_identical(na_case$kept, "B")
})

test_that("KIT-432 T11 (S4, synthetic rows): the losing gene of a shared entry keeps no annotation, not even its own entry's", {
    entries <- rbind(k432Entry("E1", primary = "GA", go = "GO:0006955"), k432Entry("E2", primary = "GA; GB", go = "GO:0005515"))
    res <- k432Match(entries, c("GA", "GB"), logcpm = c(GA = 1, GB = 2))
    expect_identical(res$gene_go$Entry, "GB")
    expect_identical(res$gene_go$go_id, "GO:0005515")
    expect_identical(k432Status(res, "GA"), "reduced")
    expect_identical(res$status$kept_gene[res$status$gene == "GA"], "GB")
    expect_identical(res$status$entries[res$status$gene == "GA"], 2L)
    higher <- k432Match(entries, c("GA", "GB"), logcpm = c(GA = 2, GB = 1))
    expect_identical(higher$gene_go$Entry, "GA")
    expect_identical(higher$gene_go$go_id, "GO:0005515; GO:0006955")
})

test_that("KIT-432 T11 (synthetic rows): a symbol that is one gene's primary name and another's synonym is the first gene", {
    entries <- rbind(k432Entry("A1", primary = "GENA", synonym = "OLD1", go = "GO:0006955"),
        k432Entry("B1", primary = "GENB", synonym = "GENA", go = "GO:0005515"))
    res <- k432Match(entries, "GENA")
    expect_identical(res$gene_go$Entry, "GENA")
    expect_identical(res$gene_go$go_id, "GO:0006955")
    expect_identical(res$status$entries, 1L)
})

test_that("KIT-432 T11 (S3, synthetic rows): synonym-only matches are attributed only when nothing matches by a primary, locus or ORF name", {
    entries <- rbind(k432Entry("A1", primary = "GENA", synonym = "OLD1", go = "GO:0006955"),
        k432Entry("C1", primary = "GENC", synonym = "SHARED", go = "GO:0006955"),
        k432Entry("D1", primary = "GEND", synonym = "SHARED", go = "GO:0005515"))
    res <- k432Match(entries, c("OLD1", "SHARED"))
    expect_identical(k432Status(res, "OLD1"), "matched")
    expect_identical(res$gene_go$go_id[res$gene_go$Entry == "OLD1"], "GO:0006955")
    # a synonym-only id reaching two distinct genes is ambiguous
    expect_identical(k432Status(res, "SHARED"), "ambiguous")
    expect_false("SHARED" %in% res$gene_go$Entry)
    expect_identical(res$counts$ambiguous, 1L)
    expect_identical(res$counts$matched, 1L)
})

test_that("KIT-432 T11 (synthetic rows): two genes reaching one id through primary or locus names are ambiguous", {
    entries <- rbind(k432Entry("E1", primary = "P1", oln = "L1", go = "GO:0006955"),
        k432Entry("E2", primary = "P2", oln = "L1", go = "GO:0005515"))
    res <- k432Match(entries, c("L1", "P1"))
    expect_identical(k432Status(res, "L1"), "ambiguous")
    expect_identical(k432Status(res, "P1"), "matched")
    expect_identical(res$counts$ambiguous, 1L)
    expect_identical(res$counts$matched, 1L)
})

test_that("KIT-432 T11 (synthetic rows): the entries of one gene are united; Reviewed is reviewed when any entry is", {
    entries <- rbind(k432Entry("G1", primary = "GENU", go = "GO:0006955", reviewed = "reviewed"),
        k432Entry("G2", primary = "GENU", go = "GO:0005515", reviewed = "unreviewed"),
        k432Entry("G3", primary = "GENV", go = "GO:0006955", reviewed = "unreviewed"))
    res <- k432Match(entries, c("GENU", "GENV"))
    expect_identical(res$gene_go$Entry, c("GENU", "GENV"))
    expect_identical(res$gene_go$go_id, c("GO:0005515; GO:0006955", "GO:0006955"))
    expect_identical(res$gene_go$Reviewed, c("reviewed", "unreviewed"))
    expect_identical(res$status$entries, c(2L, 1L))
})

test_that("KIT-432 T11 (Q1, recorded answer): only the named organism's entries are kept and the others are counted", {
    rows <- k432Rows("uniprot-dnaa.tsv")
    expect_identical(length(unique(rows$organism_id)), 6L)
    res <- k432Match(rows, "dnaA", taxon = "93061")
    expect_identical(res$gene_go$Entry, "dnaA")
    expect_identical(res$counts$discarded_organism, 5L)
    expect_identical(res$counts$entries_in_organism, 1L)
    expect_identical(res$status$entries, 1L)
    # its ordered locus name reaches the same entry
    by_locus <- k432Match(rows, "SAOUHSC_00001", taxon = "93061")
    expect_identical(k432Status(by_locus, "SAOUHSC_00001"), "matched")
    # another strain's tag is not reached under this taxon
    other <- k432Match(rows, "SAV0001", taxon = "93061")
    expect_identical(k432Status(other, "SAV0001"), "unmatched")
})

test_that("KIT-432 T11 (recorded answers): Ensembl gene ids attribute through xref_ensembl_full and Entrez ids through xref_geneid", {
    ensembl <- k432Rows("uniprot-ens.tsv")
    res <- k432Match(ensembl, "ENSG00000141510.20", id_type = "ensembl", taxon = "9606")
    expect_identical(k432Status(res, "ENSG00000141510.20"), "matched")
    expect_identical(res$status$entries, 3L)
    expect_identical(res$gene_go$Reviewed, "reviewed")
    expect_identical(k432Status(k432Match(ensembl, "ENSG00000999999", id_type = "ensembl", taxon = "9606"),
        "ENSG00000999999"), "unmatched")
    geneid <- k432Rows("uniprot-geneid.tsv")
    entrez <- k432Match(geneid, "7157", id_type = "geneid", taxon = "9606")
    expect_identical(k432Status(entrez, "7157"), "matched")
    expect_identical(entrez$status$entries, 3L)
    expect_identical(k432Status(k432Match(geneid, "7158", id_type = "geneid", taxon = "9606"), "7158"), "unmatched")
})

test_that("KIT-432 T11: the recorded summary holds counts only, never an identifier", {
    rows <- rbind(k432Rows("uniprot-yeast_p1.tsv"), k432Rows("uniprot-yeast_p2.tsv"))
    ids <- c("HHF1", "HHF2", "TFC3", "ZZZ1")
    de <- data.frame(gene = ids, logCPM = c(5, 8, 6, 3), stringsAsFactors = FALSE)
    res <- trxEnrichmentUniprotAnnotations(de, "gene", "559292", fetch = k432FetchOf(rows))
    text <- paste(names(unlist(res$summary)), unlist(res$summary), collapse = " ")
    for (id in c(ids, "P02309", "P34111")) expect_false(grepl(id, text, fixed = TRUE), info = id)
    expect_true(all(c("ids", "matched", "ambiguous", "reduced", "unmatched", "id_type", "queries", "pages") %in%
        names(res$summary)))
    expect_identical(res$summary$id_type, "gene_exact")
    expect_identical(res$summary$release, "2026_04")
})

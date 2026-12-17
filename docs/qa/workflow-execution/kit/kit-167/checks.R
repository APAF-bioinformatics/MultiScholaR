# KIT-167 B2: the checks of section 6.3 and the kernels a `route: "none"` data set calls. Functions
# only; the declaration names the one each data set runs. The resolver is the package's own
# (mapStrainToReference), never re-implemented here.

K167_MAP_COLUMNS <- c("strain_accession", "reference_accession", "map_status", "reference_accession_used")

#' The package's resolver. `header_classes = NULL` (the default) leaves the argument out, so the shipped
#' default applies (`c("refseq", "ncbi_cds", "plain", "uniprot")`); an arm that must select one class passes it
#' (K167M-03: V8 `"plain"` for its constructions, V1 `"uniprot"` for a UniProt reference mapped on itself).
k167Map <- function(strain_faa, reference, header_classes = NULL, threads = 1L, ...,
                    resolver = MultiScholaR::mapStrainToReference) {
    args <- list(strain_faa, reference = reference, threads = threads, ...)
    if (!is.null(header_classes)) args$header_classes <- header_classes
    do.call(resolver, args)
}

#' The shipped reference's list form, restricted to the accessions of `reference_faa` (a construction's R')
k167ReferenceList <- function(shipped_name, reference_faa = NULL, scratch = tempfile("k167-ref-")) {
    ref <- utils::getFromNamespace("resolveMappingReference", "MultiScholaR")(shipped_name)
    xref <- ref$xref
    fasta <- ref$fasta
    if (!is.null(reference_faa)) {
        dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
        tab <- utils::getFromNamespace("readReferenceCrossReferenceTable", "MultiScholaR")(ref$xref)
        heads <- grep("^>", readLines(reference_faa, warn = FALSE), value = TRUE)
        acc <- vapply(strsplit(sub("^>", "", heads), "|", fixed = TRUE), function(p) if (length(p) >= 2L) p[[2L]] else p[[1L]], "")
        xref <- file.path(scratch, "xref.tsv")
        utils::write.table(tab[tab$Entry %in% acc, , drop = FALSE], xref, sep = "\t", quote = FALSE,
                           row.names = FALSE, na = "")
        fasta <- reference_faa
    }
    list(fasta = fasta, xref = xref, name = ref$name, uniprot_taxon = ref$uniprot_taxon,
         string_species = ref$string_species, kegg_code = ref$kegg_code, locus_pattern = ref$locus_pattern)
}

#' The V8 arm's table: map a construction's strain proteins (plain headers) against its R' and return the
#' harness's DA table: `feature_id` the strain id, `contrast` "map", `log2fc` the partner's code
#' (`k167AccOrder()`; NA without a partner), `p` pident / 100 (1 without a partner), `s_own` 0 for a
#' one_to_one call and 1 otherwise, `called_own` for a one_to_one call. The partner is in
#' `reference_accession_used`.
k167KernelV8 <- function(strain_faa, reference_faa, shipped_name, threads = 1L) {
    ref <- k167ReferenceList(shipped_name, reference_faa)
    res <- k167Map(strain_faa, ref, header_classes = "plain", threads = threads)
    m <- res$mapping
    one <- m$map_status == "one_to_one" & !is.na(m$reference_accession_used)
    cand <- if (is.null(m$top_hit_is_candidate)) FALSE else m$top_hit_is_candidate %in% TRUE
    data.frame(feature_id = m$strain_accession, assay = "all", contrast = "map",
               log2fc = ifelse(one, match(m$reference_accession_used, k167AccOrder()), NA_integer_),
               p = ifelse(one & !is.na(m$pident), m$pident / 100, 1), s_own = ifelse(one, 0, 1),
               call_statistic = paste0(m$map_status, ifelse(cand, "|cand", "")), called_own = one,
               mean_expression = NA_real_,
               stringsAsFactors = FALSE)
}

#' V1 on a self-mapping. `mapping` has strain_accession, reference_accession, reference_accession_used,
#' map_status; `groups` (accession, group, kind) lists the identical or contained groups; `proteins`
#' (accession, length) is the reference. Counts: (i) wrong_partner, (ii) self_missing, (iii)
#' group_not_tie, (iv) unlisted_long (no candidate self-hit, longer than 50 residues) and the list.
k167V1 <- function(mapping, groups, proteins, long = 50L) {
    one <- mapping$map_status == "one_to_one"
    wrong <- sum(one & !is.na(mapping$reference_accession_used) &
                     mapping$reference_accession_used != mapping$strain_accession)
    grouped <- mapping$strain_accession %in% groups$accession[groups$kind == "identical"]
    # only the contained protein is outside (6.3, V1 (ii)); its containers (same group id `C<contained>`) are checked
    contained_acc <- unique(sub("^C", "", groups$group[groups$kind == "contained"]))
    contained <- mapping$strain_accession %in% contained_acc
    no_hit <- mapping$map_status %in% c("no_hit", "below_threshold")
    self_missing <- sum(!grouped & !contained & !no_hit & !(one & mapping$reference_accession_used == mapping$strain_accession),
                        na.rm = TRUE)
    group_not_tie <- sum(grouped & mapping$map_status != "tie")
    nh <- mapping$strain_accession[no_hit]
    len <- proteins$length[match(nh, proteins$accession)]
    list(wrong_partner = as.integer(wrong), self_missing = as.integer(self_missing),
         group_not_tie = as.integer(group_not_tie), unlisted_long = as.integer(sum(len > long)),
         no_self_hit = data.frame(accession = nh, length = len, stringsAsFactors = FALSE))
}

#' V2: shuffle (Fisher-Yates on residues, seed 20261123) or reverse every sequence of a FASTA
k167ShuffleFasta <- function(path, out, mode = c("shuffle", "reverse"), seed = 20261123L) {
    mode <- match.arg(mode)
    lines <- readLines(path, warn = FALSE)
    head <- grep("^>", lines)
    ends <- c(head[-1L] - 1L, length(lines))
    old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
    on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    res <- character()
    for (i in seq_along(head)) {
        aa <- strsplit(paste(lines[(head[i] + 1L):ends[i]], collapse = ""), "")[[1L]]
        aa <- if (mode == "shuffle") aa[sample.int(length(aa))] else rev(aa)
        res <- c(res, lines[head[i]], paste(aa, collapse = ""))
    }
    writeLines(res, out)
    invisible(out)
}

#' V2/V3/V6: status counts and the one_to_one list of a mapping
k167StatusCounts <- function(mapping) {
    t <- table(mapping$map_status)
    data.frame(status = names(t), n = as.integer(t), stringsAsFactors = FALSE)
}

#' V4: exact comparison of observed counts with `expected-v4.tsv` (columns item, expected)
k167V4 <- function(observed, expected) {
    m <- merge(expected, observed, by = "item", all = TRUE, suffixes = c("_expected", "_observed"))
    m$equal <- !is.na(m$expected) & !is.na(m$observed) & m$expected == m$observed
    m
}

#' V5: agreement with the authors' accession (UPI): categories sum to the population
k167V5Categories <- function(mapping, authors_upi, own_upi) {
    pop <- mapping$strain_accession %in% authors_upi$strain_accession
    m <- mapping[pop, , drop = FALSE]
    a <- authors_upi$upi[match(m$strain_accession, authors_upi$strain_accession)]
    mine <- own_upi$upi[match(m$reference_accession, own_upi$accession)]
    resolvable <- !is.na(a)
    cat <- ifelse(!resolvable, "authors_accession_not_resolvable",
           ifelse(m$map_status == "no_hit", "no_best_hit",
           ifelse(!is.na(mine) & mine == a & m$map_status == "one_to_one", "same_accession_one_to_one",
           ifelse(!is.na(mine) & mine == a, "same_accession_other_status", "different_accession"))))
    t <- table(cat)
    list(population = nrow(m), resolved_share = mean(resolvable),
         categories = data.frame(category = names(t), n = as.integer(t), stringsAsFactors = FALSE))
}

#' V9b: share of pairs whose gene symbols agree (case-insensitive)
k167V9b <- function(pairs) {
    ok <- !is.na(pairs$strain_gene) & !is.na(pairs$reference_gene)
    eq <- tolower(pairs$strain_gene[ok]) == tolower(pairs$reference_gene[ok])
    list(n = sum(ok), equal = sum(eq), share = if (any(ok)) mean(eq) else NA_real_,
         disagreeing = pairs[ok, , drop = FALSE][!eq, , drop = FALSE])
}

#' V10: share of blastp one_to_one pairs the shipped configuration reproduces
k167V10 <- function(blastp_pairs, mapping) {
    one <- mapping[mapping$map_status == "one_to_one", , drop = FALSE]
    at <- match(blastp_pairs$strain_accession, one$strain_accession)
    same <- !is.na(at) & one$reference_accession_used[at] == blastp_pairs$reference_accession
    list(n = nrow(blastp_pairs), reproduced = sum(same), share = if (nrow(blastp_pairs)) mean(same) else NA_real_,
         different_partner = sum(!is.na(at) & !same))
}

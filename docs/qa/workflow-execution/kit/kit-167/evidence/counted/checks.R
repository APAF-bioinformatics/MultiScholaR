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

#' The package's search vector with exactly two values replaced: `--masking tantan` and `--ext banded-slow`
#' (DIAMOND's defaults for the two settings the package pins; K167M-04). Every other element is unchanged.
k167TantanArguments <- function(args) {
    for (flag in c("--masking", "--ext")) {
        i <- match(flag, args)
        if (is.na(i)) stop("the shipped search vector has no ", flag)
        args[[i + 1L]] <- c("--masking" = "tantan", "--ext" = "banded-slow")[[flag]]
    }
    args
}

#' V6's `map_tantan` arm: the package's own mapping with the search vector it builds rewritten by
#' `k167TantanArguments()` (the binding is replaced for the call and restored on exit), so makedb, the
#' reverse search, the resolver (`resolveReciprocalBestHits`) and the table are the package's. No package change.
k167MapTantan <- function(strain_faa, reference, header_classes = NULL, threads = 1L, ...) {
    ns <- asNamespace("MultiScholaR")
    orig <- get("diamondSearchArguments", envir = ns)
    unlockBinding("diamondSearchArguments", ns)
    on.exit({
        assign("diamondSearchArguments", orig, envir = ns)
        lockBinding("diamondSearchArguments", ns)
    }, add = TRUE)
    assign("diamondSearchArguments", function(...) k167TantanArguments(orig(...)), envir = ns)
    k167Map(strain_faa, reference, header_classes = header_classes, threads = threads, ...)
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
k167KernelV8 <- function(strain_faa, reference_faa, shipped_name, threads = 1L, unit = NULL) {
    ref <- k167ReferenceList(shipped_name, reference_faa)
    res <- k167Map(strain_faa, ref, header_classes = "plain", threads = threads)
    m <- res$mapping
    one <- m$map_status == "one_to_one" & !is.na(m$reference_accession_used)
    cand <- if (is.null(m$top_hit_is_candidate)) FALSE else m$top_hit_is_candidate %in% TRUE
    data.frame(feature_id = if (is.null(unit)) m$strain_accession else paste0(unit, "|", m$strain_accession),
               assay = "all", contrast = "map",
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

#' V5's authors' reference as the package's list form (K167M-08): the captured UniParc FASTA with its headers
#' rewritten in memory to `>tr|UPI...|UPI...` (sequences untouched) and a minimal cross-reference table (Entry
#' only), so the shipped `mapStrainToReference` maps against it and the partner is already a UPI.
k167V5Reference <- function(uniparc_fasta, scratch = tempfile("k167-v5-")) {
    dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
    lines <- readLines(uniparc_fasta, warn = FALSE)
    is_head <- startsWith(lines, ">")
    upi <- sub("^>(UPI[0-9A-F]+).*$", "\\1", lines[is_head])
    if (anyNA(upi) || any(!grepl("^UPI[0-9A-F]+$", upi))) stop("a UniParc header has no UPI identifier")
    lines[is_head] <- paste0(">tr|", upi, "|", upi)
    fasta <- file.path(scratch, "authors.faa")
    writeLines(lines, fasta)
    xref <- file.path(scratch, "authors-xref.tsv")
    utils::write.table(data.frame(Entry = upi, `Gene Names (primary)` = "", `Gene Names (ordered locus)` = "",
                                  STRING = "", KEGG = "", check.names = FALSE),
                       xref, sep = "\t", quote = FALSE, row.names = FALSE)
    list(fasta = fasta, xref = xref, name = "authors-uniparc", uniprot_taxon = "1", string_species = NA_character_,
         kegg_code = "upi", locus_pattern = "^$")
}

#' V5: agreement with the authors' hit. `hits` is the population, every DIA-quantified protein with an authors' hit
#' (`strain_accession`, `authors_accession`); `accession_upi` (`accession`, `upi`) resolves the authors' accession to
#' its UPI (NULL for B36, whose authors' reference is the shipped K-12 and is compared by accession). Categories sum
#' to the population: `no_mapping_row`, `status_<map_status>` for a protein not `one_to_one`, `authors_unresolved`,
#' `same_partner` and `different_partner` (a `one_to_one` protein against the authors' hit). Exact intervals on
#' `same_partner` over the population, and `evaluable` is FALSE below 90 percent resolved.
k167V5Categories <- function(mapping, hits, accession_upi = NULL, conf = 0.95) {
    ref <- if (is.null(accession_upi)) hits$authors_accession else accession_upi$upi[match(hits$authors_accession, accession_upi$accession)]
    resolvable <- !is.na(ref)
    at <- match(hits$strain_accession, mapping$strain_accession)
    status <- mapping$map_status[at]
    partner <- mapping$reference_accession_used[at]
    cat <- ifelse(is.na(at), "no_mapping_row",
           ifelse(!resolvable, "authors_unresolved",
           ifelse(status != "one_to_one" | is.na(partner), paste0("status_", status),
           ifelse(partner == ref, "same_partner", "different_partner"))))
    t <- table(cat)
    n <- nrow(hits)
    same <- sum(cat == "same_partner")
    ci <- if (n > 0L) msrval::valInterval(as.integer(same), "clopper_pearson", conf = conf, n = as.integer(n),
                                          scope = "within_run") else NULL
    list(population = n, resolved_share = if (n) mean(resolvable) else NA_real_,
         evaluable = n > 0L && mean(resolvable) >= 0.90,
         categories = data.frame(category = names(t), n = as.integer(t), stringsAsFactors = FALSE),
         per_protein = data.frame(strain_accession = hits$strain_accession, category = cat, stringsAsFactors = FALSE),
         same_share = if (n) same / n else NA_real_, ci_low = if (n) ci$ci_low else NA_real_,
         ci_high = if (n) ci$ci_high else NA_real_)
}

# ---- V7: the platform-identity lines (K167M-14) ----
# One line per (stage, strain, threads, field): `KIT167 <stage> <strain> <threads> <field> <value>`. Fields: the
# decision-table SHA-256 (the four columns of K167_MAP_COLUMNS), the SHA-256 of the full canonical mapping text
# (the numeric columns), the row count, the status counts, and the processor model and `avx512f`. The reader
# treats a missing, duplicated, malformed or empty line as no result, never as a pass.
K167_V7_FIELDS <- c("decision_sha256", "full_sha256", "rows", "status_counts", "cpu_model", "avx512f")
K167_V7_STRAINS <- c("B36", "KPC2", "BPH2900", "HKU419")
K167_V7_THREADS <- c(1L, 4L)

k167CanonicalText <- function(table) utils::getFromNamespace("canonicalReferenceMappingText", "MultiScholaR")(table)
k167Sha256Raw <- function(text) digest::digest(text, algo = "sha256", serialize = FALSE)

#' The decision-table hash of a mapping (radix order by strain accession, 17 digits, LF)
k167DecisionHash <- function(mapping) k167Sha256Raw(k167CanonicalText(mapping[, K167_MAP_COLUMNS, drop = FALSE]))

#' The hash of the full canonical text of the mapping table (every column, numbers at 17 digits)
k167FullHash <- function(mapping) k167Sha256Raw(k167CanonicalText(mapping))

k167V7Lines <- function(mapping, stage, strain, threads, cpu_model = "unknown", avx512f = NA) {
    counts <- table(mapping$map_status)
    value <- c(decision_sha256 = k167DecisionHash(mapping), full_sha256 = k167FullHash(mapping),
               rows = as.character(nrow(mapping)),
               status_counts = paste(sprintf("%s=%d", names(counts), as.integer(counts)), collapse = ";"),
               cpu_model = gsub("[[:space:]]+", "_", cpu_model), avx512f = as.character(avx512f))
    sprintf("KIT167 %s %s %d %s %s", stage, strain, as.integer(threads), K167_V7_FIELDS, value[K167_V7_FIELDS])
}

#' Read the KIT167 lines of a log. Fail closed: `ok` is TRUE only when every expected cell has every field
#' exactly once, each value non-empty, and no line is malformed.
k167V7Read <- function(log_lines, stage, strains = K167_V7_STRAINS, threads = K167_V7_THREADS) {
    # the shape check applies to the lines of the requested stage only (the DIAMOND step prints a 3-token
    # `KIT167 executable_sha256 <hash>` line in the same job log; K167B-04)
    lines <- log_lines[startsWith(log_lines, paste0("KIT167 ", stage, " "))]
    parts <- strsplit(lines, " ", fixed = TRUE)
    bad <- lengths(parts) != 6L
    tab <- do.call(rbind, lapply(parts[!bad], function(p) data.frame(stage = p[[2L]], strain = p[[3L]], threads = p[[4L]],
                                                                       field = p[[5L]], value = p[[6L]], stringsAsFactors = FALSE)))
    if (is.null(tab)) tab <- data.frame(stage = character(), strain = character(), threads = character(),
                                         field = character(), value = character())
    tab <- tab[tab$stage == stage, , drop = FALSE]
    want <- expand.grid(strain = strains, threads = as.character(threads), field = K167_V7_FIELDS, stringsAsFactors = FALSE)
    key <- paste(tab$strain, tab$threads, tab$field)
    wkey <- paste(want$strain, want$threads, want$field)
    problems <- c(if (any(bad)) sprintf("%d malformed KIT167 line(s)", sum(bad)),
                  if (anyDuplicated(key)) "a duplicated KIT167 line",
                  if (any(!wkey %in% key)) sprintf("%d missing KIT167 line(s)", sum(!wkey %in% key)),
                  if (any(!key %in% wkey)) "an unexpected KIT167 line",
                  if (any(!nzchar(tab$value))) "an empty value")
    list(ok = length(problems) == 0L, problems = problems, table = tab)
}

#' The lifecycle's seed-0 SF370 main construction mapped at threads 1 and 4 and printed in the V7 grammar as
#' strain `SF370s0` (K167B-17): the one call path of the Windows leg (stage `win-lc`) and of the Linux lifecycle
#' (its own stage label). `con` is the regenerated construction; `map` and `reflist` are stubbed only by tests.
k167V7ConstructionLines <- function(con, work_dir, stage, cpu_model = "unknown", avx512f = NA, threads = c(1L, 4L),
                                    upid = "UP000000750", map = k167Map, reflist = k167ReferenceList) {
    k167WriteConstruction(con, work_dir, upid, 0L, "main")
    files <- k167ConstructionFileNames(upid, 0L, "main")
    strain_faa <- file.path(work_dir, files[["strain"]])
    reference_faa <- file.path(work_dir, files[["reference"]])
    unlist(lapply(threads, function(th) {
        res <- map(strain_faa, reflist(upid, reference_faa), header_classes = "plain", threads = th)
        k167V7Lines(res$mapping, stage, "SF370s0", th, cpu_model = cpu_model, avx512f = avx512f)
    }))
}

#' Compare two platforms' cells: the decision hash must be equal in every cell (hard); the full-text hash is
#' reported beside it (numeric columns). No result unless both readings are complete.
k167V7Compare <- function(a, b) {
    if (!isTRUE(a$ok) || !isTRUE(b$ok)) {
        return(list(result = "no_result", problems = c(a$problems, b$problems), cells = NULL))
    }
    pick <- function(t, f) stats::setNames(t$value[t$field == f], paste(t$strain[t$field == f], t$threads[t$field == f]))
    d_a <- pick(a$table, "decision_sha256")
    d_b <- pick(b$table, "decision_sha256")[names(d_a)]
    f_a <- pick(a$table, "full_sha256")
    f_b <- pick(b$table, "full_sha256")[names(f_a)]
    cells <- data.frame(cell = names(d_a), decision_equal = unname(d_a == d_b), full_equal = unname(f_a == f_b[names(d_a)]),
                        stringsAsFactors = FALSE)
    list(result = if (all(cells$decision_equal)) "identical" else "different", problems = character(), cells = cells)
}

#' V9b: share of pairs whose gene symbols agree (case-insensitive)
k167V9b <- function(pairs) {
    ok <- !is.na(pairs$strain_gene) & !is.na(pairs$reference_gene)
    eq <- tolower(pairs$strain_gene[ok]) == tolower(pairs$reference_gene[ok])
    list(n = sum(ok), equal = sum(eq), share = if (any(ok)) mean(eq) else NA_real_,
         disagreeing = pairs[ok, , drop = FALSE][!eq, , drop = FALSE])
}

# ---- V10: blastp reciprocal best hits (K167M-18) ----
K167_BLAST_FIELDS <- c("qseqid", "sseqid", "pident", "length", "qstart", "qend", "qlen", "sstart", "send", "slen",
                       "evalue", "bitscore")

#' The blastp arguments of V10: soft masking, Smith-Waterman traceback, e-value 1e-5, all hits (a large
#' `-max_target_seqs`), tabular output with the columns the coverage rule needs (blastp has no scovhsp).
k167BlastArgs <- function(query, db, out, threads = 1L) {
    c("-query", query, "-db", db, "-out", out, "-seg", "yes", "-soft_masking", "true", "-use_sw_tback",
      "-evalue", "1e-5", "-max_target_seqs", "100000", "-num_threads", as.character(threads),
      "-outfmt", paste("6", paste(K167_BLAST_FIELDS, collapse = " ")))
}

#' Reciprocal best blastp hits: the best hit per direction (highest bitscore) among hits with e <= `evalue` whose
#' query and subject coverage (from qstart/qend/qlen and sstart/send/slen) are both >= `coverage` percent; a pair is
#' kept when each protein is the other's best. A tie on the best bitscore leaves the protein without a pair.
k167BlastPairs <- function(forward, reverse, coverage = 80, evalue = 1e-5) {
    best <- function(h, q, s) {
        h <- h[h$evalue <= evalue & 100 * (abs(h$qend - h$qstart) + 1) / h$qlen >= coverage &
                   100 * (abs(h$send - h$sstart) + 1) / h$slen >= coverage, , drop = FALSE]
        h <- h[order(h[[q]], -h$bitscore), , drop = FALSE]
        top <- h[!duplicated(h[[q]]), , drop = FALSE]
        tied <- unique(h[[q]][duplicated(h[[q]]) & h$bitscore == stats::ave(h$bitscore, h[[q]], FUN = max)])
        top[!top[[q]] %in% tied, c(q, s), drop = FALSE]
    }
    f <- best(forward, "qseqid", "sseqid")
    r <- best(reverse, "qseqid", "sseqid")
    keep <- r$sseqid[match(f$sseqid, r$qseqid)] == f$qseqid
    keep[is.na(keep)] <- FALSE
    data.frame(strain_accession = f$qseqid[keep], reference_accession = f$sseqid[keep], stringsAsFactors = FALSE)
}

#' V10: share of blastp one_to_one pairs the shipped configuration reproduces
k167V10 <- function(blastp_pairs, mapping) {
    one <- mapping[mapping$map_status == "one_to_one", , drop = FALSE]
    at <- match(blastp_pairs$strain_accession, one$strain_accession)
    same <- !is.na(at) & one$reference_accession_used[at] == blastp_pairs$reference_accession
    list(n = nrow(blastp_pairs), reproduced = sum(same), share = if (nrow(blastp_pairs)) mean(same) else NA_real_,
         different_partner = sum(!is.na(at) & !same))
}

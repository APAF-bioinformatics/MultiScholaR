# KIT-167 check arms (K167M-17, 27.15 "checks" data set): one unit per check, one custom arm `chk`, one metric
# `k167MetricCheck`. A check unit returns ONE result row; its counts travel in `call_statistic` as
# `primary=<n>;<field>=<n>;...` (the same pattern as the E8 metrics' `status`) and the metric reads them back.
# Sourced beside ticket.R, construct-v8.R, score-k167.R and checks.R. The lifecycle runs each check on the blind
# seed-0 SF370 construction or on a toy fixture generated in memory from it (never a real result), plus the real
# HKU419 mapping (V6, descriptive).
#
# Units (lifecycle): v1_UP000000750 (shipped SF370 self-map), v2_shuffle_s0, v2_reverse_s0, v3_cross_s0 (seed-0 strain
# against the shipped K-12), v4_toy, v5_toy, v6_HKU419_map_t4, v6_HKU419_map_t1, v6_HKU419_tantan_t4, v9_toy, v10_s0, v7_s0 (the Linux lines of the V7 comparison, K167B-17).

K167_SEED0_UNIT <- "UP000000750_s0_main"

#' Make the shipped engine findable for the package's own resolver (`MultiScholaR.diamond_path`); the package checks
#' its SHA-256 against the pin before every mapping
k167EnsureEngine <- function(path) {
    path <- normalizePath(path, mustWork = TRUE)   # the package runs the engine from another working directory
    Sys.chmod(path, "0755")
    options(MultiScholaR.diamond_path = path)
    invisible(path)
}

# The step a check is in, a fixed id the rehearsal prints when a cell fails (no message text is ever printed)
K167_STEP <- new.env(parent = emptyenv())
K167_STEP$id <- "start"
k167Step <- function(id) {
    K167_STEP$id <- id
    invisible(id)
}

K167_STRAIN_REFERENCE <- c(B36 = "UP000000625", BPH2900 = "UP000008816", KPC2 = "UP000000265", HKU419 = "UP000000750")
K167_STRAINS <- names(K167_STRAIN_REFERENCE)
# the authors' reference proteome of each strain (research note A.2; B36 is compared by accession against the shipped K-12)
K167_AUTHORS_PROTEOME <- c(B36 = NA_character_, KPC2 = "UP000001734", BPH2900 = "UP000000530", HKU419 = "UP000002436")

#' The counted check units (6.3; unit ids as the counted declaration's units tables): V1 per reference, V2 and V3 on
#' the strains the ticket names, V4/V5/V9/V10 per strain, V6 per strain and masking at threads 4 and 1, and the
#' determinism repeat of V6 at threads 1 (`map_t1_rep`, K167M-14). V7's Linux lines are rendered from V6's units.
k167CountedCheckUnits <- function() {
    u <- list(
        paste0("v1_", K167_STRAIN_REFERENCE),
        c("v2_shuffle_B36", "v2_shuffle_BPH2900", "v2_reverse_B36", "v2_reverse_BPH2900"),
        "v3_B36_NCTC8325",
        paste0("v4_", K167_STRAINS),
        paste0("v5_", K167_STRAINS),
        paste0("v6_", rep(K167_STRAINS, each = 2L), "_", c("map", "tantan"), "_t4"),
        paste0("v6_", rep(K167_STRAINS, each = 2L), "_", c("map", "tantan"), "_t1"),
        paste0("v6_", K167_STRAINS, "_map_t1_rep"),
        paste0("v9_", K167_STRAINS),
        paste0("v10_", K167_STRAINS))
    unit <- unlist(u)
    data.frame(unit = unit, check = sub("_.*$", "", unit), stringsAsFactors = FALSE)
}

k167CheckUnits <- function(set = get0("K167_CHECK_SET", ifnotfound = "lifecycle")) {
    if (identical(set, "counted")) return(k167CountedCheckUnits())
    stopifnot(identical(set, "lifecycle"))
    data.frame(
        unit = c("v1_UP000000750", "v2_shuffle_s0", "v2_reverse_s0", "v3_cross_s0", "v4_toy", "v5_toy",
                 "v6_HKU419_map_t4", "v6_HKU419_map_t1", "v6_HKU419_tantan_t4", "v9_toy", "v10_s0", "v7_s0"),
        check = c("v1", "v2", "v2", "v3", "v4", "v5", "v6", "v6", "v6", "v9", "v10", "v7"),
        stringsAsFactors = FALSE)
}

#' The strain of a counted unit id (`v6_B36_map_t4` -> B36); NA for a unit without one
k167UnitStrain <- function(unit) {
    hit <- K167_STRAINS[vapply(K167_STRAINS, function(s) grepl(paste0("_", s, "(_|$)"), unit), NA)]
    if (length(hit) == 1L) hit else NA_character_
}

#' The threads of a V6 unit id: `_t1` or `_t4`, optionally followed by `_rep`; any other id is an error
k167UnitThreads <- function(unit) {
    m <- regmatches(unit, regexec("_t([14])(_rep)?$", unit))[[1L]]
    if (length(m) != 3L) stop("no threads in unit id ", unit)
    as.integer(m[[2L]])
}

#' A role entry `role` or `role|member` (an archive member), resolved through the harness
k167RolePath <- function(r) {
    p <- strsplit(r, "|", fixed = TRUE)[[1L]]
    if (length(p) == 2L) msrval::valInputPath(p[[1L]], p[[2L]]) else msrval::valInputPath(p[[1L]])
}

#' The manifest roles each check unit reads (all through `valInputPath`)
k167CheckRoles <- function(unit) {
    ref <- function(upid) c(fasta = sprintf("ref_%s_fasta", upid), xref = sprintf("ref_%s_xref", upid))
    if (identical(get0("K167_CHECK_SET", ifnotfound = "lifecycle"), "counted")) {
        s <- k167UnitStrain(unit)
        sref <- if (is.na(s)) NA_character_ else K167_STRAIN_REFERENCE[[s]]
        strain <- c(strain = sprintf("strain_%s_fasta", s))
        return(switch(sub("_.*$", "", unit),
                      v1 = ref(sub("^v1_", "", unit)),
                      v2 = c(strain, ref(sref)),
                      v3 = c(strain, ref(K167_STRAIN_REFERENCE[["BPH2900"]])),
                      v4 = c(gff = sprintf("geo_%s_gff", s), gtf = sprintf("geo_%s_gtf", s),
                             counts = sprintf("geo_%s_counts", s), dia = sprintf("dia_%s_results", s),
                             dda = sprintf("dda_%s_mq|txt/proteinGroups.txt", s)),
                      v5 = c(strain, ref(sref), dia = sprintf("dia_%s_results", s),
                             if (!is.na(K167_AUTHORS_PROTEOME[s])) c(authors = sprintf("authors_%s_uniparc", K167_AUTHORS_PROTEOME[[s]]),
                                                                     accession_upi = "authors_accession_upi")),
                      v6 = c(strain, ref(sref)),
                      v9 = c(strain, ref(sref), geo_gff = sprintf("geo_%s_gff", s),
                             genome_gff = sprintf("genome_%s_gff", sref)),
                      v10 = c(strain, ref(sref), engine = "engine_blastp", engine_md5 = "engine_blastp_md5"),
                      stop("no roles for check unit ", unit)))
    }
    switch(sub("_.*$", "", unit),
           v1 = ref("UP000000750"),
           v2 = ref("UP000000750"),
           v3 = c(ref("UP000000750"), k12_fasta = "ref_UP000000625_fasta", k12_xref = "ref_UP000000625_xref"),
           v4 = ref("UP000000750"),
           v5 = ref("UP000000750"),
           v6 = c(ref("UP000000750"), strain = "strain_HKU419_fasta"),
           v9 = ref("UP000000750"),
           v7 = ref("UP000000750"),
           v10 = c(ref("UP000000750"), engine = "engine_blastp", engine_md5 = "engine_blastp_md5"),
           stop("no roles for check unit ", unit))
}

# ---- the result row and the metric ----

k167ChkText <- function(primary, fields = list()) {
    f <- c(primary = primary, unlist(fields))
    paste(sprintf("%s=%s", names(f), as.character(f)), collapse = ";")
}

#' A list of rows in one cell-text field: entries separated by "," and their parts by ":"; any character that would break
#' the field syntax (";", "=", ",", ":", '"', whitespace) inside a value becomes "_"
k167PackList <- function(...) {
    parts <- lapply(list(...), function(x) gsub("[;=,:\"[:space:]]", "_", as.character(x)))
    if (!length(parts[[1L]])) return("")
    paste(do.call(paste, c(parts, sep = ":")), collapse = ",")
}

k167ChkRow <- function(unit, text) {
    # the primary count goes into log2fc: the harness's scored table has estimate but no call_statistic, and a finite
    # estimate keeps the row in the accuracy view (lifecycle run 50148876178)
    primary <- suppressWarnings(as.numeric(sub("^primary=([^;]*).*$", "\\1", text)))
    data.frame(feature_id = paste0(unit, "|result"), assay = "all", contrast = "map", log2fc = primary, p = 1,
               s_own = 0, call_statistic = text, called_own = TRUE, mean_expression = NA_real_,
               stringsAsFactors = FALSE)
}

#' The truth of a check unit: one row, class `chk|<check>`
k167CheckTruth <- function(unit) {
    ck <- k167CheckUnits()
    data.frame(key = paste0(unit, "|result"), class = paste0("chk|", ck$check[match(unit, ck$unit)]),
               expected = NA_real_, truth_status = "ok", stringsAsFactors = FALSE)
}

#' The metric of a check unit: `value` is the check's primary count, `status` its text; NA and
#' `not_applicable` on the rows of any other unit
k167MetricCheck <- function(rows, ...) {
    cls <- as.character(rows$class)
    if (!length(cls) || !all(startsWith(cls, "chk|"))) return(list(value = NA_real_, status = "not_applicable"))
    value <- as.numeric(rows$estimate[[1L]])
    list(value = value, status = sprintf("primary=%s", format(value, scientific = FALSE)))
}

# ---- the blind seed-0 construction, written as the V8 arm writes it ----

k167SeedZero <- function(inputs) {
    k167Step("seed0")
    con <- k167VerifiedUnit(K167_SEED0_UNIT, inputs$files$fasta)
    dir <- tempfile("k167-s0-")
    k167WriteConstruction(con, dir, "UP000000750", 0L, "main")
    f <- k167ConstructionFileNames("UP000000750", 0L, "main")
    list(con = con, dir = dir, strain = file.path(dir, f[["strain"]]), reference = file.path(dir, f[["reference"]]))
}

k167SeedZeroMapping <- function(s0, threads = 4L) {
    k167Step("map")
    k167Map(s0$strain, k167ReferenceList("UP000000750", s0$reference), header_classes = "plain",
            threads = threads)$mapping
}

# ---- the checks ----

#' V1: the shipped SF370 reference mapped against itself (UniProt headers)
k167ChkV1 <- function(unit, inputs) {
    k167Step("map")
    ref <- k167ReadFasta(inputs$files$fasta)
    groups <- k167Groups(ref[nchar(ref$sequence) >= 30L, , drop = FALSE])
    m <- k167Map(inputs$files$fasta, k167ReferenceList("UP000000750"), header_classes = "uniprot", threads = 4L)$mapping
    v <- k167V1(m, groups, data.frame(accession = ref$accession, length = nchar(ref$sequence), stringsAsFactors = FALSE))
    k167ChkText(v$wrong_partner, list(self_missing = v$self_missing, group_not_tie = v$group_not_tie,
                                      unlisted_long = v$unlisted_long, proteins = nrow(ref)))
}

#' V2: the seed-0 strain against its R' shuffled (Fisher-Yates on residues, seed 20261123) or reversed
k167ChkV2 <- function(unit, inputs, mode) {
    s0 <- k167SeedZero(inputs)
    shuffled <- file.path(s0$dir, paste0(mode, ".reference.faa"))
    k167ShuffleFasta(s0$reference, shuffled, mode = mode, seed = 20261123L)
    m <- k167Map(s0$strain, k167ReferenceList("UP000000750", shuffled), header_classes = "plain", threads = 4L)$mapping
    st <- k167StatusCounts(m)
    k167ChkText(sum(m$map_status == "one_to_one"), list(rows = nrow(m), statuses = nrow(st)))
}

#' V3: the seed-0 strain against another shipped reference (K-12), descriptive
k167ChkV3 <- function(unit, inputs) {
    s0 <- k167SeedZero(inputs)
    m <- k167Map(s0$strain, k167ReferenceList("UP000000625"), header_classes = "plain", threads = 4L)$mapping
    k167ChkText(sum(m$map_status == "one_to_one"), list(rows = nrow(m)))
}

#' V4 on a toy annotation written from the seed-0 strain ids with known counts: n genes with a protein, 10
#' pseudo-gene CDS rows without a protein id, 3 extra loci that repeat the protein id of loci 1 to 3
k167ToyAnnotation <- function(ids, dir) {
    n <- length(ids)
    lt <- sprintf("LT%06d", seq_len(n))
    gff_row <- function(type, locus, attrs, i) {
        paste("toyseq", "toy", type, 100L * i, 100L * i + 90L, ".", "+", if (type == "CDS") "0" else ".", attrs, sep = "\t")
    }
    rows <- character()
    for (i in seq_len(n)) {
        rows <- c(rows, gff_row("gene", lt[[i]], sprintf("ID=gene-%s;locus_tag=%s", lt[[i]], lt[[i]]), i),
                  gff_row("CDS", lt[[i]], sprintf("ID=cds-%s;Parent=gene-%s;locus_tag=%s;protein_id=%s", lt[[i]], lt[[i]], lt[[i]], ids[[i]]), i))
    }
    for (k in 1:10) {
        l <- sprintf("LTP%05d", k)
        rows <- c(rows, gff_row("CDS", l, sprintf("ID=cds-%s;locus_tag=%s;pseudo=true", l, l), n + k))
    }
    for (k in 1:3) {
        l <- sprintf("LTD%05d", k)
        rows <- c(rows, gff_row("CDS", l, sprintf("ID=cds-%s;locus_tag=%s;protein_id=%s", l, l, ids[[k]]), n + 10L + k))
    }
    gff <- file.path(dir, "toy.gff3")
    writeLines(c("##gff-version 3", rows), gff)
    gtf_rows <- vapply(rows[grepl("\tCDS\t", rows)], function(r) {
        f <- strsplit(r, "\t", fixed = TRUE)[[1L]]
        a <- strsplit(strsplit(f[[9L]], ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
        a <- stats::setNames(vapply(a, `[`, "", 2L), vapply(a, `[`, "", 1L))
        at <- paste0('gene_id "', a[["locus_tag"]], '"; locus_tag "', a[["locus_tag"]], '";',
                     if (!is.na(a["protein_id"])) paste0(' protein_id "', a[["protein_id"]], '";') else "")
        paste(f[[1L]], f[[2L]], "CDS", f[[4L]], f[[5L]], ".", "+", "0", at, sep = "\t")
    }, "")
    gtf <- file.path(dir, "toy.gtf")
    writeLines(unname(gtf_rows), gtf)
    dia <- file.path(dir, "toy-dia.tsv")
    writeLines(c("WP", ids[1:100], ids[1:7]), dia)
    expected <- c(gff_cds_rows = n + 13L, gff_cds_with_protein_id = n + 3L, gff_cds_without_protein_id = 10L,
                  gff_distinct_protein_ids = n, gff_protein_ids_on_several_locus_tags = 3L,
                  gff_locus_tags_with_protein = n + 3L, gtf_cds_rows = n + 13L, dia_distinct_wp = 100L)
    list(gff = gff, gtf = gtf, dia = dia, expected = expected)
}

k167ChkV4 <- function(unit, inputs) {
    s0 <- k167SeedZero(inputs)
    k167Step("parse")
    k167Step("toy_write")
    toy <- k167ToyAnnotation(s0$con$strain$id, s0$dir)
    ns <- asNamespace("MultiScholaR")
    k167Step("parse_gff")
    g <- get("readGff3Cds", ns)(toy$gff)$rows
    k167Step("parse_gtf")
    t <- get("readGtfCds", ns)(toy$gtf)$rows
    k167Step("count")
    cds <- g[g$type == "CDS", , drop = FALSE]
    with <- cds[!is.na(cds$protein_id), , drop = FALSE]
    per_pid <- tapply(with$locus_tag, with$protein_id, function(x) length(unique(x)))
    wp <- unique(utils::read.delim(toy$dia, colClasses = "character")$WP)
    observed <- c(gff_cds_rows = nrow(cds), gff_cds_with_protein_id = nrow(with),
                  gff_cds_without_protein_id = sum(is.na(cds$protein_id)),
                  gff_distinct_protein_ids = length(unique(with$protein_id)),
                  gff_protein_ids_on_several_locus_tags = sum(per_pid > 1L),
                  gff_locus_tags_with_protein = length(unique(with$locus_tag)), gtf_cds_rows = sum(t$type == "CDS"),
                  dia_distinct_wp = sum(wp %in% with$protein_id))
    cmp <- k167V4(data.frame(item = names(observed), observed = as.integer(observed)),
                  data.frame(item = names(toy$expected), expected = as.integer(toy$expected)))
    k167ChkText(sum(!cmp$equal), list(items = nrow(cmp), cds_rows = unname(observed[["gff_cds_rows"]])))
}

#' V5 on the seed-0 mapping with a toy authors' table: every fifth mapped protein's authors' accession is a
#' different protein, every twentieth is not resolvable; the partners are expressed as UPI by the same toy table
k167ChkV5 <- function(unit, inputs) {
    s0 <- k167SeedZero(inputs)
    m <- k167SeedZeroMapping(s0)
    acc <- s0$con$reference$accession
    upi <- data.frame(accession = acc, upi = sprintf("UPI%010d", seq_along(acc)), stringsAsFactors = FALSE)
    upi$upi[seq(20L, length(acc), by = 20L)] <- NA_character_
    used <- m$reference_accession_used
    m$reference_accession_used <- upi$upi[match(used, upi$accession)]
    one <- which(!is.na(used))
    hits <- data.frame(strain_accession = m$strain_accession[one], authors_accession = used[one], stringsAsFactors = FALSE)
    flip <- seq(5L, nrow(hits), by = 5L)
    hits$authors_accession[flip] <- acc[(match(hits$authors_accession[flip], acc) %% length(acc)) + 1L]
    v <- k167V5Categories(m, hits, upi)
    cat <- stats::setNames(v$categories$n, v$categories$category)
    n_of <- function(nm) if (nm %in% names(cat)) cat[[nm]] else 0L
    k167ChkText(v$population, list(same_partner = n_of("same_partner"), different_partner = n_of("different_partner"),
                                   evaluable = as.integer(v$evaluable)))
}

#' V6: the real HKU419 strain against the shipped SF370 reference (descriptive), at the unit's threads and masking
k167ChkV6 <- function(unit, inputs) {
    k167Step("map")
    th <- if (grepl("_t1$", unit)) 1L else 4L
    fn <- if (grepl("tantan", unit)) k167MapTantan else k167Map
    res <- fn(inputs$files$strain, k167ReferenceList("UP000000750"), threads = th)
    m <- res$mapping
    st <- table(m$map_status)
    k167ChkText(sum(m$map_status == "one_to_one"), list(rows = nrow(m), decision_sha256 = k167DecisionHash(m),
                                                        statuses = paste(sprintf("%s:%d", names(st), as.integer(st)), collapse = ",")))
}

#' V9 and V9b on toy coordinates: the seed-0 one_to_one pairs, the strain genes in id order, the R' loci in file order
k167ChkV9 <- function(unit, inputs) {
    s0 <- k167SeedZero(inputs)
    m <- k167SeedZeroMapping(s0)
    one <- m[m$map_status == "one_to_one" & !is.na(m$reference_accession_used), , drop = FALSE]
    pairs <- data.frame(strain = one$strain_accession, ref = one$reference_accession_used, stringsAsFactors = FALSE)
    strain_order <- sort(s0$con$strain$id, method = "radix")
    ref_order <- s0$con$reference$accession
    v <- k167V9(pairs, strain_order, ref_order, blocks = 20L)
    ctl <- k167V9Control(pairs, strain_order, ref_order, seed = 167301L, blocks = 20L)
    sym <- data.frame(strain_gene = paste0("g", seq_len(nrow(pairs))), reference_gene = paste0("g", seq_len(nrow(pairs))),
                      stringsAsFactors = FALSE)
    sym$reference_gene[seq(7L, nrow(sym), by = 7L)] <- "other"
    b <- k167V9b(sym)
    k167ChkText(v$n, list(pairs = nrow(pairs), share = sprintf("%.6f", v$share), control = sprintf("%.6f", ctl$share),
                          deletions_defined = sum(!is.na(v$deletions)), v9b_equal = b$equal, v9b_n = b$n))
}

#' V10 on the seed-0 inputs with the pinned BLAST+ (checksum verified), both directions
k167ChkV10 <- function(unit, inputs) {
    s0 <- k167SeedZero(inputs)
    k167Step("blast_setup")
    want <- strsplit(readLines(inputs$files$engine_md5, warn = FALSE)[[1L]], "\\s+")[[1L]][[1L]]
    if (!identical(unname(tools::md5sum(inputs$files$engine)), want)) stop("the BLAST+ archive differs from its md5")
    k167Step("blast_untar")
    ex <- tempfile("k167-blast-")
    utils::untar(inputs$files$engine, exdir = ex, tar = "internal")
    bin <- list.files(ex, "^blastp$", recursive = TRUE, full.names = TRUE)[[1L]]
    mk <- file.path(dirname(bin), "makeblastdb")
    Sys.chmod(c(bin, mk), "0755")
    run <- function(prog, args) {
        args <- vapply(args, function(x) if (grepl("[[:space:]]", x)) shQuote(x) else x, "")   # system2 does not quote
        out <- suppressWarnings(system2(prog, args, stdout = TRUE, stderr = TRUE))
        st <- attr(out, "status")
        if (!is.null(st) && st != 0L) stop(basename(prog), " failed: ", paste(utils::tail(out, 3L), collapse = " "))
        invisible(out)
    }
    k167Step("blast_run")
    db_r <- file.path(s0$dir, "dbr"); db_s <- file.path(s0$dir, "dbs")
    k167Step("makeblastdb")
    run(mk, c("-in", s0$reference, "-dbtype", "prot", "-out", db_r))
    run(mk, c("-in", s0$strain, "-dbtype", "prot", "-out", db_s))
    k167Step("blastp_fwd")
    fwd <- file.path(s0$dir, "fwd.tsv"); rev <- file.path(s0$dir, "rev.tsv")
    run(bin, k167BlastArgs(s0$strain, db_r, fwd, threads = 4L))
    k167Step("blastp_rev")
    run(bin, k167BlastArgs(s0$reference, db_s, rev, threads = 4L))
    k167Step("blast_read")
    rd <- function(f) {
        h <- utils::read.delim(f, header = FALSE, col.names = K167_BLAST_FIELDS, stringsAsFactors = FALSE)
        h$sseqid <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", h$sseqid)
        h$qseqid <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", h$qseqid)
        h
    }
    k167Step("blast_pairs")
    pairs <- k167BlastPairs(rd(fwd), rd(rev))
    m <- k167SeedZeroMapping(s0)
    v <- k167V10(pairs, m)
    k167ChkText(v$n, list(reproduced = v$reproduced, different_partner = v$different_partner))
}

#' V7 (Linux side, K167B-17): the seed-0 SF370 main construction mapped at threads 1 and 4 and printed in the V7
#' grammar under stage `linux-lc`; the lines go to the job log for `k167V7Read(..., "linux-lc", strains = "SF370s0")`.
k167ChkV7 <- function(unit, inputs) {
    k167Step("seed0")
    con <- k167VerifiedUnit(K167_SEED0_UNIT, inputs$files$fasta)
    k167Step("map")
    ci <- tryCatch(readLines("/proc/cpuinfo", warn = FALSE), error = function(e) character())
    model <- sub("^[^:]*:\\s*", "", grep("^model name", ci, value = TRUE)[1L])
    avx <- any(grepl("^flags.*\\bavx512f\\b", ci))
    lines <- k167V7ConstructionLines(con, tempfile("k167-v7-"), "linux-lc", cpu_model = model, avx512f = avx)
    cat(lines, sep = "\n")
    cat("\n")
    k167ChkText(length(lines), list(threads = 2L))
}

# ---- the counted checks (6.3) on the real strains and references ----
# Every counted unit reads its inputs through the manifest roles of `k167CheckRoles` and returns ONE result row whose
# text carries the fields the counted reader (`counted-reader.R`) needs. Nothing here prints a result.

k167CpuInfo <- function() {
    ci <- tryCatch(readLines("/proc/cpuinfo", warn = FALSE), error = function(e) character())
    model <- sub("^[^:]*:\\s*", "", grep("^model name", ci, value = TRUE)[1L])
    list(model = if (is.na(model)) "unknown" else gsub("[[:space:]]+", "_", model),
         avx512f = any(grepl("^flags.*\\bavx512f\\b", ci)))
}

#' V1 on one shipped reference mapped against itself (UniProt headers); the counts of (i) to (iv)
k167CntV1 <- function(unit, inputs) {
    upid <- sub("^v1_", "", unit)
    k167Step("map")
    ref <- k167ReadFasta(inputs$files$fasta)
    groups <- k167Groups(ref[nchar(ref$sequence) >= 30L, , drop = FALSE])
    m <- k167Map(inputs$files$fasta, k167ReferenceList(upid), header_classes = "uniprot", threads = 4L)$mapping
    v <- k167V1(m, groups, data.frame(accession = ref$accession, length = nchar(ref$sequence), stringsAsFactors = FALSE))
    k167ChkText(v$wrong_partner, list(self_missing = v$self_missing, group_not_tie = v$group_not_tie,
                                      unlisted_long = v$unlisted_long, no_self_hit = nrow(v$no_self_hit),
                                      groups = nrow(groups), proteins = nrow(ref)))
}

#' V2 (one_to_one against a shuffled or reversed own reference) and V3 (the strain against the other species)
k167CntNegative <- function(unit, inputs) {
    k167Step("map")
    ref_faa <- inputs$files$fasta
    upid <- if (grepl("^v3_", unit)) K167_STRAIN_REFERENCE[["BPH2900"]] else K167_STRAIN_REFERENCE[[k167UnitStrain(unit)]]
    if (grepl("^v2_", unit)) {
        mode <- if (grepl("shuffle", unit)) "shuffle" else "reverse"
        ref_faa <- tempfile("k167-neg-", fileext = ".faa")
        k167ShuffleFasta(inputs$files$fasta, ref_faa, mode = mode, seed = 20261123L)
        reflist <- k167ReferenceList(upid, ref_faa)
    } else {
        reflist <- k167ReferenceList(upid)
    }
    m <- k167Map(inputs$files$strain, reflist, threads = 4L)$mapping
    k167ChkText(sum(m$map_status == "one_to_one"), list(rows = nrow(m)))
}

#' V6 per strain against its own reference at the unit's threads and masking; carries the six V7 fields
k167CntV6 <- function(unit, inputs) {
    k167Step("map")
    s <- k167UnitStrain(unit)
    fn <- if (grepl("_tantan_", unit)) k167MapTantan else k167Map
    res <- fn(inputs$files$strain, k167ReferenceList(K167_STRAIN_REFERENCE[[s]]), threads = k167UnitThreads(unit))
    m <- res$mapping
    st <- table(m$map_status)
    cpu <- k167CpuInfo()
    k167ChkText(sum(m$map_status == "one_to_one"),
                list(rows = nrow(m), decision_sha256 = k167DecisionHash(m), full_sha256 = k167FullHash(m),
                     status_counts = paste(sprintf("%s=%d", names(st), as.integer(st)), collapse = ","),
                     cpu_model = cpu$model, avx512f = cpu$avx512f))
}

# V4 helpers: the token rules and the join of derive-v4.sh and derive-v4b.sh (shell tools, written there)
k167TokenCount <- function(text, pattern) length(unique(regmatches(text, gregexpr(pattern, text))[[1L]]))

#' The DDA join rule (derive-v4b.sh `join_dda`): exact match, then match after stripping a trailing version suffix from
#' both sides (one protein id), then ambiguous, then unresolved
k167JoinDda <- function(majority, pid) {
    exact <- intersect(majority, pid)
    rest <- setdiff(majority, pid)
    strip <- function(x) sub("\\.[0-9]+$", "", x)
    n <- table(strip(pid))
    c <- ifelse(strip(rest) %in% names(n), as.integer(n[strip(rest)]), 0L)
    list(exact = exact, stripped = rest[c == 1L], ambiguous = rest[c > 1L], unresolved = rest[c == 0L])
}

#' The 19 V4 items of one strain from its real files (the package's GFF and GTF parsers are the code under test; the
#' DIA tokens, the DDA majority accessions and the GeneID join are read as the shell derivation reads them)
k167V4Observed <- function(strain, files) {
    ns <- asNamespace("MultiScholaR")
    g <- get("readGff3Cds", ns)(files$gff)$rows
    t <- get("readGtfCds", ns)(files$gtf)$rows
    cds <- g[g$type == "CDS", , drop = FALSE]
    with <- cds[!is.na(cds$protein_id), , drop = FALSE]
    per_pid <- tapply(with$locus_tag, with$protein_id, function(x) length(unique(x)))
    xml_dir <- tempfile("k167-xlsx-")
    utils::unzip(files$dia, files = "xl/sharedStrings.xml", exdir = xml_dir)
    ss <- paste(readLines(file.path(xml_dir, "xl", "sharedStrings.xml"), warn = FALSE), collapse = "\n")
    dia <- unique(regmatches(ss, gregexpr("WP_[0-9]*\\.[0-9][0-9]*", ss))[[1L]])
    pid <- unique(with$protein_id)
    pg <- utils::read.delim(files$dda, colClasses = "character", check.names = FALSE, quote = "", comment.char = "")
    maj <- unlist(strsplit(pg[["Majority protein IDs"]], ";", fixed = TRUE), use.names = FALSE)
    maj <- unique(maj[nzchar(maj) & !grepl("^(CON|REV)__", maj)])
    j <- k167JoinDda(maj, pid)
    keys <- unique(g$locus_tag[g$type %in% c("gene", "pseudogene", "CDS", "exon") & !is.na(g$locus_tag)])
    cnt <- utils::read.delim(files$counts, colClasses = "character", check.names = FALSE, quote = "", comment.char = "")
    ids <- unique(sub("\r$", "", cnt[["GeneID"]]))
    obs <- c(gff_cds_rows = nrow(cds), gff_cds_with_protein_id = nrow(with),
             gff_cds_without_protein_id = sum(is.na(cds$protein_id)), gff_distinct_protein_ids = length(pid),
             gff_protein_ids_on_several_locus_tags = sum(per_pid > 1L),
             gff_locus_tags_with_protein = length(unique(with$locus_tag)), gtf_cds_rows = sum(t$type == "CDS"),
             dia_distinct_wp = k167TokenCount(ss, "WP_[0-9]*\\.[0-9]"),
             dia_wp_two_digit_version_tokens = sum(grepl("WP_[0-9]*\\.[0-9][0-9][0-9]*", dia)),
             dia_wp_resolved_to_gff = length(intersect(dia, pid)), dia_wp_unresolved = length(setdiff(dia, pid)),
             dda_majority_accessions = length(maj), dda_majority_resolved_to_gff = length(j$exact),
             dda_majority_resolved_stripped = length(j$stripped),
             dda_majority_unresolved_ambiguous = length(j$ambiguous), dda_majority_unresolved = length(j$unresolved),
             geneid_in_both = length(intersect(ids, keys)), geneid_count_only = length(setdiff(ids, keys)),
             geneid_annotation_only = length(setdiff(keys, ids)))
    stats::setNames(as.integer(obs), paste0(strain, ".", names(obs)))
}

#' V4 for one strain: its 19 observed items travel in the result text; the counted reader compares all 76 items with
#' `expected-v4.tsv` and `expected-v4b.tsv` (the comparison is not made in the cell)
k167CntV4 <- function(unit, inputs) {
    k167Step("parse")
    s <- k167UnitStrain(unit)
    obs <- k167V4Observed(s, inputs$files)
    k167ChkText(length(obs), as.list(obs))
}

#' V9 and V9b for one strain: V6's `one_to_one` pairs, strain order from the GEO GFF (all CDS by start, per replicon),
#' reference order from the genome record (protein-coding loci by start, joined on `reference_locus`, else the old
#' locus tag); the share, its 20 deletion values, the shuffled control and the join counts
k167CntV9 <- function(unit, inputs) {
    k167Step("map")
    s <- k167UnitStrain(unit)
    m <- k167Map(inputs$files$strain, k167ReferenceList(K167_STRAIN_REFERENCE[[s]]), threads = 4L)$mapping
    ns <- asNamespace("MultiScholaR")
    attr_of <- get("annotationAttribute", ns)
    k167Step("annotation")
    sg <- get("readGff3Cds", ns)(inputs$files$geo_gff)$rows
    scds <- sg[sg$type == "CDS", , drop = FALSE]
    scds$id <- ifelse(is.na(scds$protein_id), scds$locus_tag, scds$protein_id)
    scds <- scds[order(scds$seqid, scds$start), , drop = FALSE]
    scds <- scds[!duplicated(scds$id), , drop = FALSE]
    strain_order <- lapply(split(scds$id, factor(scds$seqid, levels = unique(scds$seqid))), identity)
    rg <- get("readGff3Cds", ns)(inputs$files$genome_gff)$rows
    rg$old <- attr_of(rg$attributes, "old_locus_tag", "gff3")
    rcds <- rg[rg$type == "CDS" & !rg$pseudo & !is.na(rg$locus_tag), , drop = FALSE]
    rcds <- rcds[order(rcds$seqid, rcds$start), , drop = FALSE]
    rcds <- rcds[!duplicated(rcds$locus_tag), , drop = FALSE]
    ref_order <- lapply(split(rcds$locus_tag, factor(rcds$seqid, levels = unique(rcds$seqid))), identity)
    old_map <- stats::setNames(rg$locus_tag[!is.na(rg$old)], rg$old[!is.na(rg$old)])
    one <- m[m$map_status == "one_to_one" & !is.na(m$reference_accession_used), , drop = FALSE]
    loc <- one$reference_locus
    ref_locus <- ifelse(loc %in% rcds$locus_tag, loc, unname(old_map[loc]))
    ref_locus[!ref_locus %in% rcds$locus_tag] <- NA_character_
    joined <- one$strain_accession %in% scds$id & !is.na(ref_locus)
    pairs <- data.frame(strain = one$strain_accession[joined], ref = ref_locus[joined], stringsAsFactors = FALSE)
    k167Step("v9")
    v <- k167V9(pairs, strain_order, ref_order, blocks = 20L)
    ctl <- k167V9Control(pairs, strain_order, ref_order, seed = 167301L, blocks = 20L)
    sup <- v$support
    pid <- one$pident[joined]
    bin <- function(lo, hi) { u <- !is.na(sup) & !is.na(pid) & pid >= lo & pid < hi
        sprintf("%d/%d", sum(sup[u]), sum(u)) }
    sym <- data.frame(strain_gene = scds$gene[match(pairs$strain, scds$id)], reference_gene = one$reference_gene[joined],
                      strain = pairs$strain, ref = pairs$ref, stringsAsFactors = FALSE)
    b <- k167V9b(sym)
    del <- stats::setNames(sprintf("%.17g", v$deletions), sprintf("del_%02d", seq_along(v$deletions)))
    # the pair lists travel in the cell text (the published calls.tsv; a custom cell has no other channel): unsupported pairs
    # as strain:reference_locus, V9b's disagreeing pairs as strain:reference_locus:strain_gene:reference_gene (K167D-21)
    unsup <- !is.na(sup) & sup == 0
    k167ChkText(v$n, c(list(pairs = nrow(pairs), one_to_one = nrow(one), unjoined = sum(!joined),
                            share = sprintf("%.17g", v$share), control = sprintf("%.17g", ctl$share),
                            identity_ge90 = bin(90, Inf), identity_60_90 = bin(60, 90), identity_lt60 = bin(-Inf, 60),
                            v9b_equal = b$equal, v9b_n = b$n, supported = sum(sup == 1, na.rm = TRUE),
                            decision_sha256 = k167DecisionHash(m)), as.list(del),
                       list(unsupported = k167PackList(pairs$strain[unsup], pairs$ref[unsup]),
                            v9b_diff = k167PackList(b$disagreeing$strain, b$disagreeing$ref, b$disagreeing$strain_gene,
                                                    b$disagreeing$reference_gene))))
}

#' V10 for one strain: blastp reciprocal best hits (pinned BLAST+, checksum verified) against the shipped mapping
k167CntV10 <- function(unit, inputs) {
    s <- k167UnitStrain(unit)
    k167Step("blast_setup")
    want <- strsplit(readLines(inputs$files$engine_md5, warn = FALSE)[[1L]], "\\s+")[[1L]][[1L]]
    if (!identical(unname(tools::md5sum(inputs$files$engine)), want)) stop("the BLAST+ archive differs from its md5")
    ex <- tempfile("k167-blast-")
    utils::untar(inputs$files$engine, exdir = ex, tar = "internal")
    bin <- list.files(ex, "^blastp$", recursive = TRUE, full.names = TRUE)[[1L]]
    mk <- file.path(dirname(bin), "makeblastdb")
    Sys.chmod(c(bin, mk), "0755")
    run <- function(prog, args) {
        args <- vapply(args, function(x) if (grepl("[[:space:]]", x)) shQuote(x) else x, "")
        out <- suppressWarnings(system2(prog, args, stdout = TRUE, stderr = TRUE))
        st <- attr(out, "status")
        if (!is.null(st) && st != 0L) stop(basename(prog), " failed: ", paste(utils::tail(out, 3L), collapse = " "))
        invisible(out)
    }
    dir <- tempfile("k167-v10-"); dir.create(dir)
    db_r <- file.path(dir, "dbr"); db_s <- file.path(dir, "dbs")
    k167Step("makeblastdb")
    run(mk, c("-in", inputs$files$fasta, "-dbtype", "prot", "-out", db_r))
    run(mk, c("-in", inputs$files$strain, "-dbtype", "prot", "-out", db_s))
    fwd <- file.path(dir, "fwd.tsv"); rev <- file.path(dir, "rev.tsv")
    k167Step("blastp")
    run(bin, k167BlastArgs(inputs$files$strain, db_r, fwd, threads = 4L))
    run(bin, k167BlastArgs(inputs$files$fasta, db_s, rev, threads = 4L))
    rd <- function(f) {
        h <- utils::read.delim(f, header = FALSE, col.names = K167_BLAST_FIELDS, stringsAsFactors = FALSE)
        h$sseqid <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", h$sseqid)
        h$qseqid <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", h$qseqid)
        h
    }
    pairs <- k167BlastPairs(rd(fwd), rd(rev))
    k167Step("map")
    m <- k167Map(inputs$files$strain, k167ReferenceList(K167_STRAIN_REFERENCE[[s]]), threads = 4L)$mapping
    v <- k167V10(pairs, m)
    k167ChkText(v$n, list(reproduced = v$reproduced, different_partner = v$different_partner))
}

#' V5 (descriptive): agreement with the authors' hits. The population is every DIA-quantified protein with an authors' hit,
#' read from the sheet `AllProteinsNorm` of `Results<strain>.xlsx` (public PRIDE CC0 files): the strain accession is the column
#' `Name` (WP_...), the authors' accession the column `Uniprot` (an empty cell means no hit); the checked B36 workbook has 2,335
#' rows and 2,229 hits. B36's authors' reference is the shipped K-12 reviewed entries (compared by accession); the other
#' three are the captured UniParc proteomes (partner and authors' accession both expressed as UPI).
k167CntV5 <- function(unit, inputs) {
    s <- k167UnitStrain(unit)
    k167Step("read_workbook")
    sheet <- readxl::read_excel(inputs$files$dia, sheet = "AllProteinsNorm", col_types = "text")
    if (!all(c("Name", "Uniprot") %in% names(sheet))) stop("the DIA workbook lacks the columns Name and Uniprot")
    got <- !is.na(sheet$Uniprot)
    # the authors' accession as F3 normalised it when it built authors-accession-upi.tsv (pass2-inputs.R): `sp|..|..` reduced to
    # the accession, whitespace trimmed, the isoform suffix `-n` removed (K167D-17)
    authors <- sub("-[0-9]+$", "", trimws(sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", sheet$Uniprot[got])))
    hits <- data.frame(strain_accession = sheet$Name[got], authors_accession = authors, stringsAsFactors = FALSE)
    k167Step("map")
    if (is.na(K167_AUTHORS_PROTEOME[[s]])) {
        lines <- readLines(inputs$files$fasta, warn = FALSE)
        head <- which(startsWith(lines, ">"))
        keep <- unlist(lapply(seq_along(head), function(i) {
            if (!startsWith(lines[[head[[i]]]], ">sp|")) return(integer())
            head[[i]]:(c(head, length(lines) + 1L)[[i + 1L]] - 1L)
        }))
        reviewed <- tempfile("k167-k12-", fileext = ".faa")
        writeLines(lines[keep], reviewed)
        m <- k167Map(inputs$files$strain, k167ReferenceList(K167_STRAIN_REFERENCE[["B36"]], reviewed), threads = 4L)$mapping
        upi <- NULL
    } else {
        m <- k167Map(inputs$files$strain, k167V5Reference(inputs$files$authors), threads = 4L)$mapping
        tab <- utils::read.delim(inputs$files$accession_upi, colClasses = "character", na.strings = "")
        tab <- tab[tab$strain == s & !is.na(tab$upi), , drop = FALSE]
        upi <- data.frame(accession = tab$accession, upi = tab$upi, stringsAsFactors = FALSE)
    }
    v <- k167V5Categories(m, hits, upi)
    cat <- stats::setNames(v$categories$n, paste0("cat_", v$categories$category))
    per <- k167PackList(v$per_protein$strain_accession, v$per_protein$category)   # K167D-21: the category of every protein
    k167ChkText(v$population, c(list(evaluable = as.integer(v$evaluable), resolved_share = sprintf("%.6f", v$resolved_share),
                                     same_share = sprintf("%.6f", v$same_share), ci_low = sprintf("%.6f", v$ci_low),
                                     ci_high = sprintf("%.6f", v$ci_high), workbook_rows = nrow(sheet)), as.list(cat),
                       list(protein_categories = per)))
}

k167CountedArm <- function(unit, inputs, check) {
    switch(check,
           v1 = k167CntV1(unit, inputs),
           v2 = k167CntNegative(unit, inputs),
           v3 = k167CntNegative(unit, inputs),
           v4 = k167CntV4(unit, inputs),
           v5 = k167CntV5(unit, inputs),
           v6 = k167CntV6(unit, inputs),
           v9 = k167CntV9(unit, inputs),
           v10 = k167CntV10(unit, inputs),
           stop("unknown counted check unit ", unit))
}

#' The `chk` arm: dispatch on the unit's check
k167CheckArm <- function(unit, inputs) {
    check <- k167CheckUnits()$check[match(unit, k167CheckUnits()$unit)]
    if (identical(get0("K167_CHECK_SET", ifnotfound = "lifecycle"), "counted")) {
        return(k167ChkRow(unit, k167CountedArm(unit, inputs, check)))
    }
    text <- switch(check,
                   v1 = k167ChkV1(unit, inputs),
                   v2 = k167ChkV2(unit, inputs, if (grepl("shuffle", unit)) "shuffle" else "reverse"),
                   v3 = k167ChkV3(unit, inputs),
                   v4 = k167ChkV4(unit, inputs),
                   v5 = k167ChkV5(unit, inputs),
                   v6 = k167ChkV6(unit, inputs),
                   v9 = k167ChkV9(unit, inputs),
                   v7 = k167ChkV7(unit, inputs),
                   v10 = k167ChkV10(unit, inputs),
                   stop("unknown check unit ", unit))
    k167ChkRow(unit, text)
}

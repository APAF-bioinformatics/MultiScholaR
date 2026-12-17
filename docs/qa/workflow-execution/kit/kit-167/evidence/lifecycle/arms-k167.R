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

k167CheckUnits <- function(set = "lifecycle") {
    stopifnot(identical(set, "lifecycle"))
    data.frame(
        unit = c("v1_UP000000750", "v2_shuffle_s0", "v2_reverse_s0", "v3_cross_s0", "v4_toy", "v5_toy",
                 "v6_HKU419_map_t4", "v6_HKU419_map_t1", "v6_HKU419_tantan_t4", "v9_toy", "v10_s0", "v7_s0"),
        check = c("v1", "v2", "v2", "v3", "v4", "v5", "v6", "v6", "v6", "v9", "v10", "v7"),
        stringsAsFactors = FALSE)
}

#' The manifest roles each check unit reads (all through `valInputPath`)
k167CheckRoles <- function(unit) {
    ref <- function(upid) c(fasta = sprintf("ref_%s_fasta", upid), xref = sprintf("ref_%s_xref", upid))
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

#' The `chk` arm: dispatch on the unit's check
k167CheckArm <- function(unit, inputs) {
    check <- k167CheckUnits()$check[match(unit, k167CheckUnits()$unit)]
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

# Sepsis parity (post hoc, descriptive): the one entry point of the parity of the sepsis case study (S. aureus BPH2900) with the published analysis.
# "compared with the published analysis (post hoc, descriptive)". Parity is agreement with another analysis, not truth or accuracy.
# Declaration: parity-declaration.tsv (the plan's hash, the ledger row, the files fixed in the freeze row, the hashes of the scripts).
#
# Modes (the runbook of the plan, 8.7; run with `Rscript --vanilla`, from an empty working folder):
#   --check      [--inputs <inputs.tsv>] [--script-sha256 <hash>]   step 1: hashes of the scripts against the declaration, of the inputs against their pins
#   --self-test                                                     step 3: synthetic fixtures; prints pass or fail per fixture and nothing else
#   --run  --inputs <inputs.tsv> --omics proteins|rna,metabolomics --out <dir> [--da-root <dir> --run-record <tsv> --regen-sums <tsv>]
#                                                                   steps 4 to 6 (laptop: `2> local-errors.log`); the console shows only the self-test
#                                                                   result, the guard status and the output hash until the written file has passed its re-read
#   --fetch --into <dir>                                            runner only: downloads the public tables by URL into <dir>, checks them against the pins and
#                                                                   writes <dir>/inputs-public.tsv (name, path, sha256; the design and GO table of the checkout included)
#   --finish     [--output <file>]                                  step 7: deletes the local condition log and local-errors.log; prints the session record
# Common: --error-log <file> (default parity-conditions.log): the only place where the text of a condition goes.
# inputs.tsv: columns name, path, sha256 (names: workbook sd7 sd9 sd10 geo_counts geo_gff maf_gc maf_lc design go mapping p3_da p3_manifest).
#   The public tables and the GEO and design files are checked against the pins below. p3_da: sha256 of the KIT-443 run record. mapping: the run record's
#   mapping_sha256. p3_manifest: the P3 integration_input.json (read for the formula, residual df and contrast).
# Runner (RNA and metabolomics): --da-root is the folder the P2 regeneration wrote (it holds integration/<omic>/...); --run-record and --regen-sums are
#   TSV files with the columns file and sha256 (the KIT-443 run record's DA tables, and the regeneration's outputs-sha256.tsv).
# Needs: base R, digest, readxl, jsonlite, arrow (and the installed MultiScholaR and GO.db for the mapping hash and the GO terms).

args <- commandArgs(trailingOnly = TRUE)
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
script_dir <- dirname(script_path)
source(file.path(script_dir, "parity-handler.R"))

`%||%` <- function(a, b) if (is.null(a)) b else a

PR_PINS <- c(
    workbook = "c2391274c0f00cdd36b87479a05e6c9ccf35556879d0a02b8f1b526a9347c5df",
    sd7 = "51e1894d826f0532e514efd5324c3fbfd2d116450080b79ae2dbca337246113e",
    sd9 = "3af158a06803175eddeaa22f0db82bf6b42ff9f03bbda46d09920e7aafab8c3e",
    sd10 = "a6b92df76c2505126e29b360efe16902c4cc6d4e170cca70b51307237ba8a50d",
    geo_counts = "c19dc404431d415abf8b06edcb66a897a9128c528940b9174df06d6411013ad1",
    geo_gff = "46f5b166e1d3d572cda14fd4b268c9254a6c1f3eb461f99e05aa5e7f0df5920b",
    maf_gc = "bba148f8a8fa6a0bb7176fab8a14eb798a11f9b1e13c2e3f8470e13a4fd2e708",
    maf_lc = "ebd7bec11b9deb2ddd4ebfb40ac220b92d0cf01e302acce050cdf013984aefe3",
    design = "4959e84fdb6015cd26bed0ba9c7945f5ad1c4ce4c4b5b07249eb51625bf561b4",
    go = "eead90181aebc00ff683e7eed6fae55e1807925181307761684d72f29fc4fff7")
PR_URLS <- c(
    workbook = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07/PXD016504/ResultsBPH2900.xlsx",
    sd7 = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-37200-w/MediaObjects/41467_2023_37200_MOESM10_ESM.xlsx",
    sd9 = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-37200-w/MediaObjects/41467_2023_37200_MOESM12_ESM.xlsx",
    sd10 = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-37200-w/MediaObjects/41467_2023_37200_MOESM13_ESM.xlsx",
    geo_counts = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/GSE152835_gene_counts.txt.gz",
    geo_gff = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/GSE152835_GCF_900620235.1_BPH2900_genomic.gff.gz",
    maf_gc = "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1898/m_MTBLS1898_GC-MS___metabolite_profiling_v2_maf.tsv",
    maf_lc = "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1898/m_MTBLS1898_LC-MS_negative_hilic_metabolite_profiling_v2_maf.tsv")
PR_CHECKOUT_FILES <- c(design = "docs/qa/workflow-execution/kit/kit-443/p0-design-bph2900.tsv",
    go = "inst/extdata/reference_mapping/references/UP000008816_go.tsv")
PR_FREE <- c("p3_manifest", "mapping")   # no file hash here (the mapping is checked by its canonical hash in its loader)
PR_SCRIPTS <- c(script_parity = "parity.R", script_handler = "parity-handler.R", script_guard = "parity-guard.R",
    script_measures = "parity-measures.R", script_rows = "parity-rows.R", script_selftest = "parity-selftest.R", script_declaration = "parity-declaration.tsv")
PR_GO_RELATIONS <- c("isa", "part of", "regulates", "positively regulates", "negatively regulates")   # the package's shipped go_propagation

pr_env <- new.env()
pr_env$inputs <- NULL
pr_env$hashes <- list()
pr_env$cache <- list()
pr_env$orient <- list()

pr_cached <- function(key, fn) {
    if (is.null(pr_env$cache[[key]])) pr_env$cache[[key]] <- fn()
    pr_env$cache[[key]]
}

pr_flags <- function(a) {
    out <- list(); i <- 1L
    while (i <= length(a)) {
        key <- a[[i]]
        if (key %in% c("--self-test", "--run", "--check", "--finish", "--fetch")) { out$mode <- key; i <- i + 1L; next }
        if (!grepl("^--[a-z0-9-]+$", key) || i == length(a)) ph_stop("E09")
        out[[sub("^--", "", key)]] <- a[[i + 1L]]
        i <- i + 2L
    }
    if (is.null(out$mode)) ph_stop("E09")
    out
}

# ---- inputs and their hashes -----------------------------------------------------------------------------------------------
pr_inputs_read <- function(path) {
    t <- utils::read.delim(path, colClasses = "character", quote = "", comment.char = "", na.strings = character(), stringsAsFactors = FALSE)
    if (!all(c("name", "path", "sha256") %in% names(t))) ph_stop("E04")
    pr_env$inputs <- t
    invisible(t)
}

#' The path of a named input after its hash was checked: a pinned name against its pin, any other against the sha256 column.
pr_path <- function(name) {
    t <- pr_env$inputs
    i <- if (is.null(t)) NA_integer_ else match(name, t$name)
    if (is.na(i)) ph_stop("E04")
    p <- t$path[[i]]
    if (!file.exists(p)) ph_stop("E04")
    if (name %in% PR_FREE) return(p)
    given <- t$sha256[[i]]
    pin <- unname(PR_PINS[name])
    if (!is.na(pin) && nzchar(given) && !identical(given, pin)) ph_stop("E03")
    want <- if (!is.na(pin)) pin else given
    got <- pg_sha256(p)
    if (!nzchar(want) || !identical(got, want)) ph_stop("E03")
    pr_env$hashes[[name]] <- got
    p
}

pr_xlsx <- function(path, sheet) {
    d <- readxl::read_excel(path, sheet = sheet, col_types = "text", .name_repair = "minimal")
    as.data.frame(d, stringsAsFactors = FALSE)
}
pr_need <- function(d, cols) { if (!all(cols %in% names(d))) ph_stop("E04"); invisible(TRUE) }
pr_num <- function(x) suppressWarnings(as.numeric(x))

# ---- the public tables -----------------------------------------------------------------------------------------------------
pr_workbook <- function() pr_cached("workbook", function() {
    path <- pr_path("workbook")
    comp <- pr_xlsx(path, "Comp 1"); allp <- pr_xlsx(path, "AllProteinsNorm")
    pr_need(comp, c("Protein", "PvalProteins", "FCProteins", "CritProt", "Name"))
    pr_need(allp, c("Protein", "X2900.RPMI", "X2900.sera", "Anova", "Anova.adj"))
    if (anyDuplicated(comp$Protein) || anyDuplicated(allp$Protein)) ph_stop("E04")
    j <- match(comp$Protein, allp$Protein)
    w <- data.frame(protein = comp$Protein, name = comp$Name, p = pr_num(comp$PvalProteins), fc = pr_num(comp$FCProteins),
        crit = !is.na(comp$CritProt) & comp$CritProt %in% c("1", "1.0", "TRUE", "yes", "Yes"),
        rpmi = pr_num(allp[["X2900.RPMI"]])[j], sera = pr_num(allp[["X2900.sera"]])[j], anova_adj = pr_num(allp[["Anova.adj"]])[j],
        stringsAsFactors = FALSE)
    w$lt <- suppressWarnings(ifelse(is.finite(w$fc) & w$fc > 0, -log2(w$fc), NA_real_))
    w$at <- pm_bh(w$p)
    pg_register(c(comp$Protein, comp$Name, pm_strip_version(comp$Name)))
    list(w = w, allp = data.frame(anova = pr_num(allp$Anova), adj = pr_num(allp[["Anova.adj"]]), stringsAsFactors = FALSE))
})

pr_sd_rows <- function(name, prefix, need) {
    path <- pr_path(name)
    sheets <- readxl::excel_sheets(path)
    sheets <- sheets[startsWith(sheets, prefix)]
    parts <- lapply(sheets, function(s) { d <- pr_xlsx(path, s); if (all(need %in% names(d))) d[need] else NULL })
    parts <- parts[!vapply(parts, is.null, logical(1))]
    if (!length(parts)) ph_stop("E04")
    d <- do.call(rbind, parts)
    d[grepl("2900", d$strain, fixed = TRUE), , drop = FALSE]
}

pr_sd9 <- function() pr_cached("sd9", function() {
    d <- pr_sd_rows("sd9", "MS2-DIA-SWATH", c("strain", "entity_id", "logFC", "FDR", "is_significant"))
    if (!nrow(d)) ph_stop("E04")
    pg_register(d$entity_id)
    data.frame(id = d$entity_id, lt = pr_num(d$logFC), at = pr_num(d$FDR), sig = tolower(trimws(d$is_significant)) == "yes", stringsAsFactors = FALSE)
})

pr_sd10 <- function(prefix) pr_cached(paste0("sd10_", prefix), function() {
    d <- pr_sd_rows("sd10", prefix, c("strain", "entity_id", "additional_id", "logFC", "FDR", "is_significant"))
    if (!nrow(d)) ph_stop("E04")
    pg_register(c(d$entity_id, d$additional_id, pm_hmdb(d$entity_id)))
    data.frame(hmdb = pm_hmdb(d$entity_id), name = d$additional_id, namekey = pm_name_key(d$additional_id), lt = pr_num(d$logFC),
        at = pr_num(d$FDR), sig = tolower(trimws(d$is_significant)) == "yes", stringsAsFactors = FALSE)
})

pr_sd7 <- function() pr_cached("sd7", function() {
    path <- pr_path("sd7"); need <- c("Entity_id", "logFC", "adj.P.Val", "FDR")
    parts <- lapply(readxl::excel_sheets(path), function(s) { d <- pr_xlsx(path, s); if (all(need %in% names(d))) list(sheet = s, d = d) else NULL })
    parts <- parts[!vapply(parts, is.null, logical(1))]
    if (length(parts) > 1L) parts <- parts[vapply(parts, function(p) grepl("2900", p$sheet, fixed = TRUE), logical(1))]
    if (length(parts) != 1L) ph_stop("E04")
    d <- parts[[1L]]$d
    pg_register(c(d$Entity_id, d$Gene_Name, d$Feature))
    data.frame(id = d$Entity_id, lt = pr_num(d$logFC), padj_given = pr_num(d[["adj.P.Val"]]), at = pr_num(d$FDR), stringsAsFactors = FALSE)
})

pr_gff <- function() pr_cached("gff", function() {
    con <- gzfile(pr_path("geo_gff"), "rt"); on.exit(close(con))
    ln <- readLines(con, warn = FALSE); ln <- ln[nzchar(ln) & !startsWith(ln, "#")]
    parts <- strsplit(ln, "\t", fixed = TRUE); parts <- parts[lengths(parts) >= 9L]
    type <- vapply(parts, function(p) p[[3L]], ""); attr <- vapply(parts, function(p) p[[9L]], "")
    attr <- attr[type == "CDS"]
    key <- function(k) sub(paste0("^;?", k, "="), "", pm_extract(attr, paste0("(^|;)", k, "=[^;]+")))
    g <- data.frame(locus = key("locus_tag"), protein = key("protein_id"), gene = key("gene"), stringsAsFactors = FALSE)
    g <- g[!is.na(g$protein) & !is.na(g$locus), , drop = FALSE]
    pg_register(c(g$locus, g$protein, g$gene))
    g
})

#' Version-stripped WP_ accession to locus tag; NA where an accession is on more than one locus tag (ambiguous).
pr_wp_locus <- function() pr_cached("wp_locus", function() {
    g <- pr_gff()
    u <- unique(data.frame(k = pm_strip_version(g$protein), locus = g$locus, stringsAsFactors = FALSE))
    n <- table(u$k)
    first <- !duplicated(u$k)
    m <- u$locus[first]; names(m) <- u$k[first]
    m[names(n)[n > 1L]] <- NA_character_
    m
})

pr_design <- function(type_pattern) {
    d <- utils::read.delim(pr_path("design"), colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
    d <- d[grepl(type_pattern, d$type, ignore.case = TRUE) & d$strain %in% "BPH2900", , drop = FALSE]
    d$run <- sub(".*?([0-9]{4,}).*", "\\1", d$sample, perl = TRUE)
    d$group <- ifelse(grepl("sera", d$growth_media, ignore.case = TRUE), "Sera", "RPMI")
    if (!nrow(d)) ph_stop("E04")
    pg_register(c(d$run, paste0("S-", d$run), d$sample))
    d
}

#' log2 of the ratio of mean CPM Sera / RPMI from the GEO counts (library-size CPM), per gene.
pr_cpm <- function() pr_cached("cpm", function() {
    d <- pr_design("arp-transcriptomics-hiseq")
    t <- utils::read.delim(gzfile(pr_path("geo_counts")), check.names = FALSE, stringsAsFactors = FALSE)
    run <- sub(".*?([0-9]{4,}).*", "\\1", names(t), perl = TRUE)
    use <- which(run %in% d$run)
    if (length(use) != nrow(d)) ph_stop("E04")
    ids <- as.character(t[[1L]])
    m <- as.matrix(t[use]); storage.mode(m) <- "double"
    cpm <- sweep(m, 2L, colSums(m, na.rm = TRUE) / 1e6, "/")
    g <- d$group[match(run[use], d$run)]
    a <- rowMeans(cpm[, g == "Sera", drop = FALSE]); b <- rowMeans(cpm[, g == "RPMI", drop = FALSE])
    pg_register(ids)
    list(id = ids, ref = suppressWarnings(ifelse(a > 0 & b > 0, log2(a / b), NA_real_)), n_samples = length(use))
})

pr_maf <- function(name, design_type) pr_cached(name, function() {
    d <- pr_design(design_type)
    t <- utils::read.delim(pr_path(name), check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "", colClasses = "character",
        na.strings = character())
    header <- names(t)
    number <- ifelse(grepl("[0-9]{4,}", header), sub(".*?([0-9]{4,}).*", "\\1", header, perl = TRUE), NA_character_)
    samples <- which(number %in% d$run)
    if (length(samples) != nrow(d) || anyDuplicated(number[samples])) ph_stop("E04")
    pr_need(t, c("metabolite", "metabolite_identification", "database_identifier"))
    m <- vapply(t[samples], pr_num, numeric(nrow(t)))
    if (is.null(dim(m))) m <- matrix(m, nrow = nrow(t))
    g <- d$group[match(number[samples], d$run)]
    a <- rowMeans(m[, g == "Sera", drop = FALSE], na.rm = TRUE); b <- rowMeans(m[, g == "RPMI", drop = FALSE], na.rm = TRUE)
    ref <- suppressWarnings(ifelse(is.finite(a) & is.finite(b) & a > 0 & b > 0, log2(a / b), NA_real_))
    meta <- data.frame(metabolite = t$metabolite, ident = t$metabolite_identification, hmdb = pm_hmdb(t$database_identifier), stringsAsFactors = FALSE)
    pg_register(c(meta$metabolite, meta$ident, meta$hmdb))
    list(meta = meta, ref = ref, n_samples = length(samples))
})

pr_mapping <- function() pr_cached("mapping", function() {
    p <- pr_path("mapping")
    tab <- if (grepl("\\.parquet$", p)) as.data.frame(arrow::read_parquet(p), stringsAsFactors = FALSE) else
        utils::read.delim(p, colClasses = "character", quote = "", comment.char = "", na.strings = c("", "NA"), check.names = FALSE, stringsAsFactors = FALSE)
    pr_need(tab, c("strain_accession", "reference_accession_used"))
    want <- pr_env$inputs$sha256[match("mapping", pr_env$inputs$name)]
    got <- utils::getFromNamespace("canonicalReferenceMappingSha256", "MultiScholaR")(tab)
    if (!nzchar(want) || !identical(got, want)) ph_stop("E03")
    pr_env$hashes[["mapping"]] <- got
    tab
})

pr_go_descendants <- function(terms) {
    edges <- AnnotationDbi::toTable(GO.db::GOBPPARENTS)
    edges <- edges[edges[[3L]] %in% PR_GO_RELATIONS, , drop = FALSE]
    all <- terms; frontier <- terms
    repeat {
        kids <- setdiff(unique(edges[[1L]][edges[[2L]] %in% frontier]), all)
        if (!length(kids)) break
        all <- c(all, kids); frontier <- kids
    }
    all
}

#' UniProt accessions of the shipped GO table annotated with GO:0006163 or GO:0006164 or a descendant (the one union of plan 6.4 group b).
pr_purine_uniprot <- function() {
    go <- utils::read.delim(pr_path("go"), quote = "", comment.char = "", colClasses = "character", na.strings = character(), check.names = FALSE)
    pr_need(go, c("Entry", "Gene Ontology IDs"))
    terms <- pr_go_descendants(c("GO:0006163", "GO:0006164"))
    keep <- vapply(strsplit(go[["Gene Ontology IDs"]], ";\\s*"), function(x) any(x %in% terms), logical(1))
    go$Entry[keep]
}

# ---- orientation and scale of the public sources (plan 4; from public data only) ---------------------------------------------
pr_orient_emit <- function(acc, omic, source, row_id, o) {
    pp_add(acc, omic, source, row_id, "orient_n", n = o$n, estimate = o$n)
    pp_add(acc, omic, source, row_id, "orient_share", n = o$n, estimate = o$share)
    pp_add(acc, omic, source, row_id, "orient_slope", n = o$n, estimate = o$slope)
    pp_add(acc, omic, source, row_id, "orient_status", label = o$status)
}

pr_orient_proteins <- function(acc) {
    w <- pr_workbook()$w
    ratio <- w$rpmi / w$sera
    ok <- is.finite(ratio) & ratio > 0 & is.finite(w$fc) & w$fc > 0
    n <- sum(ok)
    share <- if (n) mean(abs(w$fc[ok] - ratio[ok]) <= 1e-6 * abs(ratio[ok])) else NA_real_
    slope <- pm_slope(log2(w$fc[ok]), log2(ratio[ok]))
    status <- if (n < 30L) "few" else if (is.na(share) || share < 0.99) "fail" else if (is.na(slope) || slope < 0.5 || slope > 2) "scale" else "pass"
    oa <- list(n = n, share = share, slope = slope, status = status)
    pr_orient_emit(acc, "proteins", "workbook", "O-a", oa); pr_env$orient$workbook <- oa$status
    s9 <- pr_sd9(); loc <- pr_wp_locus()
    mt <- pm_match_keys(list(s9$id), list(unname(loc[pm_strip_version(w$name)])), "exact")
    ob <- pm_orient(s9$lt[mt$io], w$lt[mt$it], abs(s9$lt[mt$io]) > 0.5 & abs(w$lt[mt$it]) > 0.5)
    pr_orient_emit(acc, "proteins", "sd9", "O-b", ob); pr_env$orient$sd9 <- ob$status
}

pr_orient_rna <- function(acc) {
    s7 <- pr_sd7(); cp <- pr_cpm()
    mt <- pm_match_keys(list(s7$id), list(cp$id), "exact")
    oc <- pm_orient(s7$lt[mt$io], cp$ref[mt$it], abs(s7$lt[mt$io]) > 1)
    pr_orient_emit(acc, "rna", "sd7", "O-c", oc); pr_env$orient$sd7 <- oc$status
}

pr_orient_metab <- function(acc) {
    for (v in list(list(key = "gc", prefix = "GC-MS", maf = "maf_gc", type = "arp-metabolomics-gcms", omic = "metabolomics_gc"),
                   list(key = "lc", prefix = "LC-MS", maf = "maf_lc", type = "arp-metabolomics-lcms", omic = "metabolomics_lc"))) {
        s <- pr_sd10(v$prefix); m <- pr_maf(v$maf, v$type)
        mt <- pm_match_keys(list(s$hmdb, s$namekey), list(m$meta$hmdb, pm_name_key(m$meta$ident)), c("exact", "second_key"))
        od <- pm_orient(s$lt[mt$io], m$ref[mt$it], abs(s$lt[mt$io]) > 1)
        pr_orient_emit(acc, v$omic, "sd10", "O-d", od); pr_env$orient[[paste0("sd10_", v$key)]] <- od$status
    }
    # O-e: the log base of SD10, on the paper's own cholesterol range (pass or fail; the value is not printed)
    rows <- rbind(pr_sd10("GC-MS")[c("namekey", "lt")], pr_sd10("LC-MS")[c("namekey", "lt")])
    sel <- rows$namekey == "cholesterol" & !is.na(rows$lt)
    ok <- any(sel) && all(rows$lt[sel] >= log2(200) & rows$lt[sel] <= log2(1400))
    pp_add(acc, "metabolomics", "sd10", "O-e", "o_e_status", label = if (ok) "pass" else "fail")
    pr_env$orient$sd10_base <- if (ok) "pass" else "fail"
}

# ---- instrument rows of the public tables (plan 4: I-adj, I-sig, I-crit) -------------------------------------------------------
pr_instrument_workbook <- function(acc) {
    wb <- pr_workbook(); w <- wb$w; a <- wb$allp
    ok <- !is.na(a$anova)
    bh <- pm_bh(a$anova); bonf <- pmin(1, a$anova * sum(ok))
    both <- ok & !is.na(a$adj)
    sbh <- if (any(both)) mean(abs(bh[both] - a$adj[both]) <= 1e-8) else NA_real_
    sbf <- if (any(both)) mean(abs(bonf[both] - a$adj[both]) <= 1e-8) else NA_real_
    pp_add(acc, "proteins", "workbook", "I-adj-1", "adj1_share_bh", n = sum(both), estimate = sbh)
    pp_add(acc, "proteins", "workbook", "I-adj-1", "adj1_share_bonferroni", n = sum(both), estimate = sbf)
    pp_add(acc, "proteins", "workbook", "I-adj-1", "adj1_missing_n", n = nrow(a), estimate = sum(is.na(a$adj)))
    pp_add(acc, "proteins", "workbook", "I-adj-1", "adj1_method",
        label = if (!is.na(sbh) && sbh >= 0.99) "bh" else if (!is.na(sbf) && sbf >= 0.99) "bonferroni" else "neither")
    pp_add(acc, "proteins", "workbook", "I-crit", "crit_n", n = nrow(w), estimate = sum(w$crit))
    pp_add(acc, "proteins", "workbook", "I-crit", "crit_status", label = if (sum(w$crit) == 247L) "pass" else "fail")
    pp_add(acc, "proteins", "workbook", "W-i", "theirs_given_calls", n = sum(!is.na(a$adj)), estimate = sum(a$adj < PM$alpha, na.rm = TRUE))
}

pr_sig_rows <- function(acc, omic, source, tbl, expected) {
    rec <- sum(pm_call(tbl$at, tbl$lt, TRUE)); given <- sum(tbl$sig)
    pp_add(acc, omic, source, "I-sig", "sig_recomputed", n = nrow(tbl), estimate = rec)
    pp_add(acc, omic, source, "I-sig", "sig_given", n = nrow(tbl), estimate = given)
    pp_add(acc, omic, source, "I-sig", "sig_status", label = if (rec == given && given == expected) "pass" else "fail")
}

# ---- the application's tables (plan I-app) -------------------------------------------------------------------------------------
pr_residual_df <- function(model) {
    v <- model[["da_residual_df", exact = TRUE]]
    if (is.null(v)) return(numeric())
    entries <- if (!is.null(v[["status", exact = TRUE]])) list(v) else v
    out <- vapply(entries, function(e) as.numeric(e[["residual_df", exact = TRUE]] %||% NA_real_), numeric(1))
    out[!is.na(out)]
}

pr_app_check <- function(block, expect_formula, expect_df) {
    f <- block$model$formula %||% block$model$formula_used
    f <- gsub("\\s+", "", paste(unlist(f), collapse = ""))
    comps <- block$comparisons
    expr <- if (length(comps) == 1L) gsub("group|\\s", "", as.character(comps[[1L]]$expression %||% comps[[1L]]$name %||% "")) else NA_character_
    dfs <- pr_residual_df(block$model)
    list(status = identical(block$status, "current"), formula = identical(f, gsub("\\s+", "", expect_formula)), contrast = identical(expr, "Sera-RPMI"),
        df = is.na(expect_df) || (length(dfs) > 0L && all(dfs == expect_df)), df_value = if (length(dfs)) dfs[[1L]] else NA_real_)
}

pr_view_name <- function(manifest, pattern) {
    names <- vapply(manifest$views, function(v) as.character(v$name %||% ""), "")
    sel <- if (is.null(pattern)) names else names[grepl(pattern, names, ignore.case = TRUE)]
    if (length(sel) != 1L) ph_stop("E04")
    sel
}

#' Record and check the application's DA table (formula, residual df, contrast, status, hash); any mismatch stops that omic before a value is read.
pr_load_app <- function(acc, omic, manifest, da_path, expect_formula, expect_df, hash_name, hash_ok, view) {
    pp_add(acc, omic, "app", "I-hash", paste0("hash_", hash_name), hash = pg_sha256(da_path))
    pp_add(acc, omic, "app", "I-app", "app_hash_ok", label = if (hash_ok) "pass" else "fail")
    chk <- pr_app_check(manifest$differential_analysis, expect_formula, expect_df)
    pp_add(acc, omic, "app", "I-app", "app_status_current", label = if (chk$status) "pass" else "fail")
    pp_add(acc, omic, "app", "I-app", "app_formula_ok", label = if (chk$formula) "pass" else "fail")
    pp_add(acc, omic, "app", "I-app", "app_contrast_ok", label = if (chk$contrast) "pass" else "fail")
    pp_add(acc, omic, "app", "I-app", "app_residual_df", estimate = chk$df_value, label = if (is.na(expect_df)) "recorded" else if (chk$df) "pass" else "fail")
    vs <- Filter(function(v) identical(as.character(v$name), view), manifest$views)
    if (length(vs) == 1L && !is.null(vs[[1L]]$columns)) pp_add(acc, omic, "app", "I-n", "samples_n", estimate = as.numeric(vs[[1L]]$columns))
    if (!(hash_ok && chk$status && chk$formula && chk$contrast && chk$df)) ph_stop("E05")
    da <- as.data.frame(arrow::read_parquet(da_path), stringsAsFactors = FALSE)
    pr_need(da, c("feature_id", "comparison", "log2fc", "p_value", "p_adjusted_bh"))
    if (length(unique(da$comparison)) != 1L) ph_stop("E05")
    da
}

pr_ours_frame <- function(da, ids) {
    o <- data.frame(id = ids, lo = as.numeric(da$log2fc), po = as.numeric(da$p_value), app = as.numeric(da$p_adjusted_bh), stringsAsFactors = FALSE)
    o$ao <- pm_bh(o$po)
    o
}

pr_regen_check <- function(regen_sums, run_record, omic_dir) {
    regen <- utils::read.delim(regen_sums, colClasses = "character", quote = "", stringsAsFactors = FALSE)
    rec <- utils::read.delim(run_record, colClasses = "character", quote = "", stringsAsFactors = FALSE)
    pr_need(regen, c("file", "sha256")); pr_need(rec, c("file", "sha256"))
    rf <- rec[grepl(paste0("^integration/", omic_dir, "/da_[^/]+[.]parquet$"), rec$file), , drop = FALSE]
    if (!nrow(rf)) ph_stop("E04")
    eq <- vapply(seq_len(nrow(rf)), function(i) { j <- match(rf$file[[i]], regen$file); !is.na(j) && identical(regen$sha256[[j]], rf$sha256[[i]]) }, logical(1))
    list(n = nrow(rf), equal = sum(eq))
}

pr_regen <- function(acc, omic, opt, omic_dir) {
    r <- pr_regen_check(opt[["regen-sums"]] %||% ph_stop("E04"), opt[["run-record"]] %||% ph_stop("E04"), omic_dir)
    ok <- r$equal == r$n
    pp_add(acc, omic, "regen", "I-regen", "regen_equal", k = r$equal, estimate = r$n, label = if (ok) "pass" else "fail")
    if (!ok) ph_stop("E08")
    TRUE
}

# ---- one source of one omic ------------------------------------------------------------------------------------------------------
pr_cr <- function(id, fc) list(id = id, fc = fc)

pr_guarded <- function(acc, omic, source, fn) {
    r <- tryCatch({ fn(); NULL }, parity_error = function(e) e)
    if (!is.null(r)) {
        if (r$code %in% c("E01", "E02", "E03", "E07")) stop(r)
        pp_add(acc, omic, source, "E", "omic_status", label = r$code)
    }
    invisible(NULL)
}

pr_orient_ok <- function(key) identical(pr_env$orient[[key]], "pass") && (!key %in% c("sd10_gc", "sd10_lc") || identical(pr_env$orient$sd10_base, "pass"))

#' Match ours with theirs, build the matched table, and write every row of that source.
pr_build <- function(acc, omic, source, o, t, ko, kt, rows, fam_t, design, look, extra_excluded_ours = 0L) {
    mt <- pm_match_keys(ko, kt, c("exact", "second_key")[seq_along(ko)])
    mt$excluded_ours <- mt$excluded_ours + extra_excluded_ours
    M <- data.frame(id = sprintf("%07d", mt$io), lo = o$lo[mt$io], po = o$po[mt$io], ao = o$ao[mt$io], as = o$app[mt$io],
        lt = t$lt[mt$it], at = t$at[mt$it], ord_t = t$ord_t[mt$it], stringsAsFactors = FALSE)
    M <- M[is.finite(M$lo) & is.finite(M$lt), , drop = FALSE]
    pp_source_rows(acc, omic, source, M, rows, sum(!is.na(o$po)), fam_t, nrow(o), nrow(t), mt, design, look)
    invisible(M)
}

pr_named_proteins <- function(acc, o, w) {
    gff <- pr_gff(); map <- pr_mapping()
    isd <- unique(pm_strip_version(gff$protein[!is.na(gff$gene) & grepl("^isd[A-I]$", gff$gene)]))
    purine_up <- pr_purine_uniprot()
    purine <- unique(pm_strip_version(map$strain_accession[!is.na(map$reference_accession_used) & map$reference_accession_used %in% purine_up]))
    ko <- pm_strip_version(o$id); kw <- pm_strip_version(w$name)
    for (g in list(list(id = "a", set = isd, expected = "up"), list(id = "b", set = purine, expected = "down"))) {
        so <- pp_group_side(!is.na(ko) & ko %in% g$set, o$lo, o$po, o$ao)
        st <- pp_group_side(!is.na(kw) & kw %in% g$set, w$lt, w$p, w$at)
        pp_group_rows(acc, "proteins", "workbook", "W-ii", g$id, g$expected, so, st)
    }
}

pr_named_metab <- function(acc, views) {
    groups <- list(list(id = "c", keys = c("cholesterol", "palmiticacid", "oleicacid"), expected = "up"),
                   list(id = "d", keys = c("betaine", "dimethylglycine", "taurine"), expected = NA_character_))
    for (g in groups) {
        side <- function(who) {
            lfc <- numeric(); p <- numeric(); padj <- numeric()
            for (k in g$keys) {
                v <- if (k %in% views$gc$s$namekey) "gc" else if (k %in% views$lc$s$namekey) "lc" else NA_character_   # GC-MS first, a member once
                if (is.na(v)) next
                tbl <- views[[v]][[who]]
                idx <- which(tbl$namekey == k)
                if (length(idx) != 1L) next   # a name that occurs more than once is excluded
                if (who == "o") { lfc <- c(lfc, tbl$lo[idx]); p <- c(p, tbl$po[idx]); padj <- c(padj, tbl$ao[idx]) }
                else { lfc <- c(lfc, tbl$lt[idx]); p <- c(p, tbl$at[idx]); padj <- c(padj, tbl$at[idx]) }
            }
            pp_group_side(rep(TRUE, length(lfc)), lfc, p, padj)
        }
        pp_group_rows(acc, "metabolomics", "sd10", "M-ii", g$id, g$expected, side("o"), side("s"))
    }
}

pr_run_proteins <- function(acc) {
    omic <- "proteins"
    o <- NULL
    pr_guarded(acc, omic, "app", function() {
        p3_da <- pr_path("p3_da")
        mf <- jsonlite::fromJSON(pr_path("p3_manifest"), simplifyVector = FALSE)
        da <- pr_load_app(acc, omic, mf, p3_da, "~0+group+batch", 5, "p3_da", TRUE, pr_view_name(mf, NULL))
        o <<- pr_ours_frame(da, pm_first_wp(da$feature_id))
        pg_register(c(da$feature_id, o$id))
    })
    if (is.null(o)) return(invisible(NULL))
    pr_guarded(acc, omic, "workbook", function() {
        pr_instrument_workbook(acc)
        if (!pr_orient_ok("workbook")) ph_stop("E06")
        w <- pr_workbook()$w
        t <- data.frame(id = w$name, lt = w$lt, at = w$at, ord_t = w$p, stringsAsFactors = FALSE)
        pr_build(acc, omic, "workbook", o, t, list(o$id, pm_strip_version(o$id)), list(t$id, pm_strip_version(t$id)),
            list(pr_cr("W-i", FALSE), pr_cr("W-ii", TRUE)), sum(!is.na(w$p)), "D-PROT", "L-PROT")
        pr_named_proteins(acc, o, w)
    })
    pr_guarded(acc, omic, "sd9", function() {
        if (!pr_orient_ok("sd9")) ph_stop("E06")
        s9 <- pr_sd9(); loc <- pr_wp_locus()
        key <- pm_strip_version(o$id)
        amb <- sum(!is.na(key) & key %in% names(loc)[is.na(loc)])
        pr_sig_rows(acc, omic, "sd9", s9, 105L)
        t <- data.frame(id = s9$id, lt = s9$lt, at = s9$at, ord_t = s9$at, stringsAsFactors = FALSE)
        wb <- pr_workbook()$w
        mt2 <- pm_match_keys(list(unname(loc[pm_strip_version(wb$name)])), list(s9$id), "exact")
        pp_add(acc, omic, "sd9", "I-adj-2", "adj2_within_n", n = length(mt2$io), estimate = sum(abs(s9$at[mt2$it] - wb$anova_adj[mt2$io]) <= 1e-6, na.rm = TRUE))
        sp <- pm_spearman(s9$at[mt2$it], wb$anova_adj[mt2$io])
        pp_add(acc, omic, "sd9", "I-adj-2", "adj2_spearman", n = sp[["n"]], estimate = sp[["rho"]])
        pr_build(acc, omic, "sd9", o, t, list(unname(loc[key])), list(t$id), list(pr_cr("S-i", FALSE), pr_cr("S-ii", TRUE)), NA_real_,
            "D-PROT", "L-PROT", extra_excluded_ours = amb)
    })
}

pr_run_rna <- function(acc, opt) {
    omic <- "rna"
    o <- NULL
    pr_guarded(acc, omic, "app", function() {
        pr_regen(acc, omic, opt, "transcriptomics")
        dir <- file.path(opt[["da-root"]] %||% ph_stop("E04"), "integration", "transcriptomics")
        mf <- jsonlite::fromJSON(file.path(dir, "integration_input.json"), simplifyVector = FALSE)
        view <- pr_view_name(mf, NULL)
        da <- pr_load_app(acc, omic, mf, file.path(dir, sprintf("da_%s.parquet", view)), "~0+group+batch", 4, "da_rna", TRUE, view)
        o <<- pr_ours_frame(da, as.character(da$feature_id))
        pg_register(da$feature_id)
    })
    if (is.null(o)) return(invisible(NULL))
    pr_guarded(acc, omic, "sd7", function() {
        if (!pr_orient_ok("sd7")) ph_stop("E06")
        s7 <- pr_sd7()
        pp_add(acc, omic, "sd7", "I-adj-3", "adj3_equal_n", n = nrow(s7), estimate = sum(abs(s7$at - s7$padj_given) <= 1e-8, na.rm = TRUE))
        t <- data.frame(id = s7$id, lt = s7$lt, at = s7$at, ord_t = s7$at, stringsAsFactors = FALSE)
        pr_build(acc, omic, "sd7", o, t, list(o$id), list(t$id), list(pr_cr("R-i", FALSE), pr_cr("R-ii", TRUE)), NA_real_, "D-RNA", "L-RNA")
    })
}

pr_run_metab <- function(acc, opt) {
    views <- list()
    cfg <- list(list(key = "gc", pattern = "GC", prefix = "GC-MS", maf = "maf_gc", type = "arp-metabolomics-gcms", omic = "metabolomics_gc", expected_sig = 17L, hash = "da_gc"),
                list(key = "lc", pattern = "LC", prefix = "LC-MS", maf = "maf_lc", type = "arp-metabolomics-lcms", omic = "metabolomics_lc", expected_sig = 13L, hash = "da_lc"))
    mf <- NULL
    pr_guarded(acc, "metabolomics", "regen", function() {
        pr_regen(acc, "metabolomics", opt, "metabolomics")
        dir <- file.path(opt[["da-root"]] %||% ph_stop("E04"), "integration", "metabolomics")
        mf <<- jsonlite::fromJSON(file.path(dir, "integration_input.json"), simplifyVector = FALSE)
        pr_env$metab_dir <- dir
    })
    if (is.null(mf)) return(invisible(NULL))
    for (v in cfg) {
        pr_guarded(acc, v$omic, "sd10", function() {
            view <- pr_view_name(mf, v$pattern)
            da <- pr_load_app(acc, v$omic, mf, file.path(pr_env$metab_dir, sprintf("da_%s.parquet", view)), "~0+group", NA_real_, v$hash, TRUE, view)
            maf <- pr_maf(v$maf, v$type)
            j <- match(da$feature_id, maf$meta$metabolite)
            if (mean(is.na(j)) > 0.5) ph_stop("E04")
            nm <- as.character(da$feature_id)
            has <- !is.na(j) & !is.na(maf$meta$ident[j]) & nzchar(maf$meta$ident[j])
            nm[has] <- maf$meta$ident[j][has]
            o <- pr_ours_frame(da, as.character(da$feature_id))
            o$hmdb <- maf$meta$hmdb[j]; o$namekey <- pm_name_key(nm)
            pg_register(c(da$feature_id, nm, o$hmdb))
            if (!pr_orient_ok(paste0("sd10_", v$key))) ph_stop("E06")
            s <- pr_sd10(v$prefix)
            pr_sig_rows(acc, v$omic, "sd10", s, v$expected_sig)
            t <- data.frame(id = s$name, lt = s$lt, at = s$at, ord_t = s$at, stringsAsFactors = FALSE)
            pr_build(acc, v$omic, "sd10", o, t, list(o$hmdb, o$namekey), list(s$hmdb, s$namekey), list(pr_cr("M-i", FALSE), pr_cr("M-ii", TRUE)), NA_real_,
                "D-METAB", "L-METAB")
            views[[v$key]] <<- list(o = o, s = s)
        })
    }
    if (length(views) == 2L) pr_guarded(acc, "metabolomics", "sd10", function() pr_named_metab(acc, views))
    invisible(NULL)
}

# ---- modes -------------------------------------------------------------------------------------------------------------------------
pr_mode_selftest <- function() {
    ok <- st_run(TRUE)
    if (!ok) quit(save = "no", status = 1L)
    invisible(TRUE)
}

pr_declared <- function() {
    d <- utils::read.delim(file.path(script_dir, "parity-declaration.tsv"), colClasses = "character", quote = "", comment.char = "", na.strings = character())
    stats::setNames(d$value, d$key)
}

pr_mode_check <- function(opt) {
    decl <- pr_declared()
    fail <- 0L
    say <- function(name, ok) { cat("check ", name, ": ", if (ok) "pass" else "fail", "\n", sep = ""); if (!ok) fail <<- fail + 1L }
    cat("R ", R.version$major, ".", R.version$minor, "\n", sep = "")
    for (nm in setdiff(names(PR_SCRIPTS), "script_declaration")) {
        f <- file.path(script_dir, PR_SCRIPTS[[nm]])
        say(nm, file.exists(f) && identical(pg_sha256(f), unname(decl[paste0("sha256:", PR_SCRIPTS[[nm]])])))
    }
    if (!is.null(opt[["script-sha256"]])) say("script_expected", identical(pg_sha256(script_path), opt[["script-sha256"]]))
    if (!is.null(opt$inputs)) {
        pr_inputs_read(opt$inputs)
        for (nm in pr_env$inputs$name) say(paste0("input_", nm), tryCatch({ pr_path(nm); TRUE }, parity_error = function(e) FALSE))
    }
    cat("CHECK ", if (fail) "fail" else "pass", "\n", sep = "")
    if (fail) quit(save = "no", status = 1L)
    invisible(TRUE)
}

pr_mode_run <- function(opt) {
    t0 <- proc.time()[["elapsed"]]
    if (!st_run(FALSE)) ph_stop("E01")
    omics <- strsplit(opt$omics %||% ph_stop("E09"), ",", fixed = TRUE)[[1L]]
    if (!length(omics) || !all(omics %in% c("proteins", "rna", "metabolomics"))) ph_stop("E09")
    out_dir <- opt$out %||% ph_stop("E09")
    pr_inputs_read(opt$inputs %||% ph_stop("E09"))
    acc <- pp_new()
    # orientation and scale of the public sources, before any application table is opened
    if ("proteins" %in% omics) pr_guarded(acc, "proteins", "public", function() pr_orient_proteins(acc))
    if ("rna" %in% omics) pr_guarded(acc, "rna", "public", function() pr_orient_rna(acc))
    if ("metabolomics" %in% omics) pr_guarded(acc, "metabolomics", "public", function() pr_orient_metab(acc))
    if ("proteins" %in% omics) pr_run_proteins(acc)
    if ("rna" %in% omics) pr_run_rna(acc, opt)
    if ("metabolomics" %in% omics) pr_run_metab(acc, opt)
    for (nm in names(pr_env$hashes)) if (paste0("hash_", nm) %in% PG_HASH_MEASURES) pp_add(acc, "run", "public", "I-hash", paste0("hash_", nm), hash = pr_env$hashes[[nm]])
    for (nm in names(PR_SCRIPTS)) {
        f <- file.path(script_dir, PR_SCRIPTS[[nm]])
        if (file.exists(f)) pp_add(acc, "run", "public", "I-hash", paste0("hash_", nm), hash = pg_sha256(f))
    }
    tab <- pp_table(acc)
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    out_file <- file.path(out_dir, sprintf("parity-aggregates-%s.tsv", gsub(",", "-", opt$omics, fixed = TRUE)))
    sha <- tryCatch(pg_write(tab, out_file), parity_error = function(e) {
        cat("GUARD refused ", paste(pg_env$last_problems, collapse = ","), "\n", sep = ""); stop(e)
    })
    cat("GUARD pass\n")
    cat("OUTPUT sha256 ", sha, "\n", sep = "")
    writeLines(readLines(out_file))
    cat("CONDITIONS warnings=", ph_env$warnings, " messages=", ph_env$messages, "\n", sep = "")
    cat("SESSION script_sha256=", pg_sha256(script_path), " output_sha256=", sha, " wall_seconds=", round(proc.time()[["elapsed"]] - t0), "\n", sep = "")
    invisible(TRUE)
}

#' Runner only: the public inputs by URL, each checked against its pin (three tries; the pin is never relaxed).
pr_mode_fetch <- function(opt) {
    into <- opt$into %||% ph_stop("E09")
    dir.create(into, showWarnings = FALSE, recursive = TRUE)
    rows <- list(); state <- "ok"
    for (nm in names(PR_URLS)) {
        dest <- file.path(into, basename(PR_URLS[[nm]]))
        got <- FALSE; downloaded <- FALSE
        for (try in 1:3) {
            ok <- tryCatch({ curl::curl_download(PR_URLS[[nm]], dest, quiet = TRUE, handle = curl::new_handle(connecttimeout = 60, timeout = 600)); TRUE },
                error = function(e) FALSE)
            downloaded <- downloaded || ok
            if (ok && identical(pg_sha256(dest), PR_PINS[[nm]])) { got <- TRUE; break }
            Sys.sleep(10 * try)
        }
        cat("fetch ", nm, ": ", if (got) "pass" else "fail", "\n", sep = "")
        if (!got) state <- if (downloaded) "E03" else "E04"
        rows[[nm]] <- data.frame(name = nm, path = dest, sha256 = PR_PINS[[nm]], stringsAsFactors = FALSE)
    }
    for (nm in names(PR_CHECKOUT_FILES)) {
        if (!file.exists(PR_CHECKOUT_FILES[[nm]])) ph_stop("E04")
        rows[[nm]] <- data.frame(name = nm, path = normalizePath(PR_CHECKOUT_FILES[[nm]]), sha256 = PR_PINS[[nm]], stringsAsFactors = FALSE)
    }
    if (!identical(state, "ok")) ph_stop(state)
    utils::write.table(do.call(rbind, rows), file.path(into, "inputs-public.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat("FETCH pass\n")
    invisible(TRUE)
}

pr_mode_finish <- function(opt) {
    for (f in unique(c(opt[["error-log"]] %||% "parity-conditions.log", "local-errors.log"))) if (file.exists(f)) unlink(f)
    if (!is.null(opt$output) && file.exists(opt$output)) cat("SESSION script_sha256=", pg_sha256(script_path), " output_sha256=", pg_sha256(opt$output), "\n", sep = "")
    cat("FINISH done\n")
    invisible(TRUE)
}

pr_main <- function(args) {
    opt <- pr_flags(args)
    ph_set_log(opt[["error-log"]] %||% "parity-conditions.log")
    for (f in c("parity-guard.R", "parity-measures.R", "parity-rows.R", "parity-selftest.R")) source(file.path(script_dir, f))
    switch(opt$mode,
        "--self-test" = pr_mode_selftest(),
        "--check" = pr_mode_check(opt),
        "--run" = pr_mode_run(opt),
        "--finish" = pr_mode_finish(opt),
        "--fetch" = pr_mode_fetch(opt),
        ph_stop("E09"))
}

ph_main(function() pr_main(args))

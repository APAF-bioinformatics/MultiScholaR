# Sepsis parity (post hoc, descriptive): the one entry point of the parity of the sepsis case study (S. aureus BPH2900) with the published analysis.
# "compared with the published analysis (post hoc, descriptive)". Parity is agreement with another analysis, not truth or accuracy.
# Declaration: parity-declaration.tsv (the plan's hash, the ledger row, the files fixed in the freeze row, the hashes of the scripts).
#
# Scope: proteins (laptop); RNA and metabolomics (runner). Metabolomics ours = the amended P2 driver's per-view DA files (plan rev 6, VAL-1142/1143/1146); when P2's record
# lacks them (rule K443M-01) the metabolomics rows say `not_run` and nothing else.
#
# MODES (Rscript --vanilla parity.R <mode> ...; on the runner the harness runs `Rscript <path>` from the test bed's root, which is the working folder)
#   --self-test                                                    synthetic fixtures; prints pass or fail per fixture and nothing else; writes parity-selftest.ok on a pass
#   --check  [--inputs <inputs.tsv>] [--script-sha256 <hash>] [--declaration-sha256 <hash>] [--bind <commit> --driver <commit>]
#                                                                  hashes of the scripts against the declaration, of the inputs against their pins (a word `unchecked` for what has no
#                                                                  hash); the mapping is loaded and its canonical hash checked here; with --bind: the test bed is the BIND commit plus
#                                                                  the parity folder, run-record.tsv and the files the driver commit changes (identical to it) only (git diff --name-status <bind> HEAD, paths only) and the self-test passed
#   --fetch  --omics <list> --into <dir> [--gated yes]             downloads the public tables the omics need into <dir>, checks them against the pins, writes <dir>/inputs-public.tsv
#                                                                  (with --gated yes: refuses unless the self-test and the check passed in this folder)
#   --public --inputs <inputs.tsv> --omics <list> --out <dir>      public tables only (loaders with their count assertions, O rows, I-adj-1/2/3, I-sig, I-crit, I-n); no application table
#   --run    --inputs <inputs.tsv> --omics <list> --out <dir> [--da-root <dir> --run-record <tsv> --regen-sums <tsv>]
#                                                                  everything; the console shows the self-test result, the guard status and the output hash until the written file passed
#                                                                  its re-read; standard output is diverted to the local condition file while it computes
#   --export-p3 --project <dir> --da <file> --run-record <tsv> --out <dir>
#                                                                  laptop, once, against the P3 project (<dir> holds .workflow-entities) and its DA table: writes p3-record.tsv, mapping.parquet
#                                                                  and inputs-p3.tsv (name, path, sha256 of p3_da, p3_record, mapping) into <out> with the package's own readers
#                                                                  (replayReferenceMapping, readReferenceMapping, buildWorkflowAnalysisRecord); nothing is typed by hand; prints codes and hashes only
#   --finish [--output <file>]                                     deletes the local condition file; prints the session record
# Common: --error-log <file> (default local-errors.log): the only place where the text of a condition goes. <list> is proteins, rna or proteins,rna.
#
# RUNBOOK (plan 8.7), laptop, proteins. Working folder empty. Input files and who writes them:
#   inputs.tsv   columns name, path, sha256 (tab separated). Written by the owner. Names for proteins:
#     workbook, sd9, geo_gff   the public tables, downloaded from the URLs of PR_URLS below (or by `--fetch --omics proteins --into <dir>`, which also writes inputs-public.tsv); the sha256
#                              column is left empty or equals the pin (the pins are checked).
#     go                       the installed app's UP000008816_go.tsv: system.file("extdata", "reference_mapping", "references", "UP000008816_go.tsv", package = "MultiScholaR");
#                              its sha256 must equal the pin of the declaration.
#     p3_da                    the P3 DA table integration/<omic dir>/da_<view>.parquet of the KIT-443 run; sha256 = the run record's sha256 of that file.
#     p3_record, mapping, p3_da  written by `--export-p3` (below), not by hand. p3_record is a two-column TSV (key, value): formula and residual_df (the P3 project's analysis record),
#                              samples_n (the distinct samples of the design the analysis record holds; NA if it holds none), da_sha256 (the DA table's sha256, equal to its row of the run record), mapping_sha256 (the stored mapping's recorded hash).
#                              mapping is mapping.parquet, the project's stored mapping table (replayReferenceMapping, which checks the canonical hash) written with arrow::write_parquet(); its sha256 column
#                              is empty: it is accepted only when the package's canonical hash of its table equals p3_record's mapping_sha256 (checked in --check, step 1, and again in --run).
#   0 --export-p3 --project <P3 project folder> --da <P3 DA table> --run-record run-record.tsv --out p3   (once; then add the public rows to inputs.tsv: inputs-p3.tsv holds p3_da, p3_record, mapping)
#   1 --check --inputs inputs.tsv --script-sha256 <hash of parity.R> --declaration-sha256 <hash of parity-declaration.tsv>
#   2 --self-test
#   3 --run --inputs inputs.tsv --omics proteins --out out
#   4 --finish --output out/parity-aggregates-proteins.tsv
# RUNBOOK, runner (RNA and metabolomics). The test bed is the BIND commit plus the amended P2 driver commit (VAL-1146) plus the parity folder and run-record.tsv (columns file, sha256:
#   the KIT-443 run record's DA tables, the metabolomics DA and features files, and for --export-p3 a row `mapping_sha256` (its sha256 column holds the run record's mapping_sha256); where it lists
#   them also the gate files), written by the coordinator from the run record, committed at the root. The metabolomics rows are written only when P2's own log printed `metabolomics DA results: written`. runner-scripts.json lists the steps in order: self-test, check --bind,
#   fetch, the P2 regeneration (through parity-p2-gate.R, which refuses unless the self-test and the check passed), run. --regen-sums is the regeneration's outputs-sha256.tsv; --da-root is
#   the regeneration's folder (it holds integration/transcriptomics/da_<view>.parquet, gate-transcriptomics.tsv, integration-da/metabolomics/da_metabolomics_<GC-MS|LC-MS>.parquet,
#   integration/metabolomics/features_metabolomics_<view>.parquet and gate-metabolomics.tsv). Formula and residual df of RNA, and the formula of the metabolomics views, come from the gate files.
# Needs: base R, digest, readxl, arrow (and the installed MultiScholaR and GO.db for the mapping hash and the GO terms; curl for --fetch).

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
PR_NEEDS <- list(proteins = c("workbook", "sd9", "geo_gff", "go"), rna = c("sd7", "geo_counts", "design"),
    metabolomics = c("sd10", "maf_gc", "maf_lc", "design"))   # the public inputs each omic needs (RNA needs no PRIDE file)
PR_OMICS <- c("proteins", "rna", "metabolomics")
PR_EMPTY_SHA <- "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
PR_METAB <- list(list(key = "gc", view = "GC-MS", maf = "maf_gc", type = "arp-metabolomics-gcms", omic = "metabolomics_gc", expected_sig = 17L, count = "sd10_gc", hash = "da_gc",
        da = "integration-da/metabolomics/da_metabolomics_GC-MS.parquet", features = "integration/metabolomics/features_metabolomics_GC-MS.parquet"),
    list(key = "lc", view = "LC-MS", maf = "maf_lc", type = "arp-metabolomics-lcms", omic = "metabolomics_lc", expected_sig = 13L, count = "sd10_lc", hash = "da_lc",
        da = "integration-da/metabolomics/da_metabolomics_LC-MS.parquet", features = "integration/metabolomics/features_metabolomics_LC-MS.parquet"))
PR_METAB_GATE <- "gate-metabolomics.tsv"
PR_NAMED_HMDB <- c(cholesterol = "HMDB0000067", palmiticacid = "HMDB0000220", oleicacid = "HMDB0000207", betaine = "HMDB0000043", dimethylglycine = "HMDB0000092", taurine = "HMDB0000251")
PR_FREE <- "mapping"   # no file hash here (the mapping is checked by its canonical hash in its loader)
PR_KNOWN_INPUTS <- c(names(PR_PINS), "p3_da", "p3_record", "mapping")
PR_SCRIPTS <- c(script_parity = "parity.R", script_handler = "parity-handler.R", script_guard = "parity-guard.R",
    script_measures = "parity-measures.R", script_rows = "parity-rows.R", script_selftest = "parity-selftest.R", script_p2gate = "parity-p2-gate.R",
    script_runner = "runner-scripts.json", script_dryrun = "dry-run-request.json", script_declaration = "parity-declaration.tsv")
PR_GO_RELATIONS <- c("isa", "part of", "regulates", "positively regulates", "negatively regulates")   # the package's shipped go_propagation
PR_MARK_SELF <- "parity-selftest.ok"
PR_MARK_CHECK <- "parity-check.ok"
PR_BIND_PREFIX <- "docs/qa/workflow-execution/kit/sepsis-parity/"
PR_COUNTS <- c(workbook_rows = 1265L, workbook_sheet2_rows = 1265L, workbook_anova_adj_missing = 1L, sd9_rows = 1264L, sd7_rows = 2684L, geo_genes = 2822L, geo_samples = 11L,
    authors_n = 12L, sd10_gc = 153L, sd10_lc = 133L)   # the recorded counts of the public tables (a failure stops that source with E04 before any application table is read)

pr_env <- new.env()
pr_env$inputs <- NULL
pr_env$hashes <- list()
pr_env$cache <- list()
pr_env$orient <- list()
pr_env$sink <- NULL

pr_cached <- function(key, fn) {
    if (is.null(pr_env$cache[[key]])) pr_env$cache[[key]] <- fn()
    pr_env$cache[[key]]
}

pr_flags <- function(a) {
    out <- list(); i <- 1L
    while (i <= length(a)) {
        key <- a[[i]]
        if (key %in% c("--self-test", "--run", "--check", "--finish", "--fetch", "--public", "--export-p3")) { out$mode <- key; i <- i + 1L; next }
        if (!grepl("^--[a-z0-9-]+$", key) || i == length(a)) ph_stop("E09")
        out[[sub("^--", "", key)]] <- a[[i + 1L]]
        i <- i + 2L
    }
    if (is.null(out$mode)) ph_stop("E09")
    out
}

pr_omics <- function(x) {
    o <- strsplit(x %||% ph_stop("E09"), ",", fixed = TRUE)[[1L]]
    if (!length(o) || !all(o %in% PR_OMICS)) ph_stop("E09")
    o
}

pr_expect <- function(x, name) { if (!identical(as.integer(x), unname(PR_COUNTS[[name]]))) ph_stop("E04"); invisible(TRUE) }

pr_sink_on <- function() {
    if (is.null(ph_env$log)) return(invisible(NULL))
    pr_env$sink <- file(ph_env$log, open = "a")
    sink(pr_env$sink)
    invisible(NULL)
}
pr_sink_off <- function() {
    if (!is.null(pr_env$sink)) { sink(); close(pr_env$sink); pr_env$sink <- NULL }
    invisible(NULL)
}

# ---- inputs and their hashes -----------------------------------------------------------------------------------------------
pr_inputs_read <- function(path) {
    if (!file.exists(path)) ph_stop("E04")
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

#' A listing with the columns file and sha256 (the run record, outputs-sha256.tsv).
pr_listing <- function(path) {
    d <- utils::read.delim(path, colClasses = "character", quote = "", comment.char = "", na.strings = character(), stringsAsFactors = FALSE)
    pr_need(d, c("file", "sha256"))
    d
}

#' The P3 run record's values (formula, residual df, sample count, DA table hash, mapping hash) from the p3_record input.
pr_record <- function() pr_cached("p3_record", function() {
    t <- utils::read.delim(pr_path("p3_record"), colClasses = "character", quote = "", comment.char = "", na.strings = character(), stringsAsFactors = FALSE)
    pr_need(t, c("key", "value"))
    need <- c("formula", "residual_df", "samples_n", "da_sha256", "mapping_sha256")
    if (anyDuplicated(t$key) || !all(need %in% t$key)) ph_stop("E04")
    stats::setNames(t$value, t$key)
})

# ---- the public tables -----------------------------------------------------------------------------------------------------
pr_workbook <- function() pr_cached("workbook", function() {
    path <- pr_path("workbook")
    comp <- pr_xlsx(path, "Comp 1"); allp <- pr_xlsx(path, "AllProteinsNorm")
    pr_need(comp, c("Protein", "PvalProteins", "FCProteins", "CritProt", "Name"))
    pr_need(allp, c("Protein", "X2900.RPMI", "X2900.sera", "Anova", "Anova.adj"))
    pr_expect(nrow(comp), "workbook_rows"); pr_expect(nrow(allp), "workbook_sheet2_rows")
    pr_expect(sum(is.na(pr_num(allp[["Anova.adj"]]))), "workbook_anova_adj_missing")
    if (anyDuplicated(comp$Protein) || anyDuplicated(allp$Protein)) ph_stop("E04")
    j <- match(comp$Protein, allp$Protein)
    if (anyNA(j)) ph_stop("E04")   # a Comp 1 protein missing from AllProteinsNorm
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
    pr_expect(nrow(d), "sd9_rows")
    pg_register(d$entity_id)
    data.frame(id = d$entity_id, lt = pr_num(d$logFC), at = pr_num(d$FDR), sig = tolower(trimws(d$is_significant)) == "yes", stringsAsFactors = FALSE)
})

pr_sd10 <- function(prefix) pr_cached(paste0("sd10_", prefix), function() {
    d <- pr_sd_rows("sd10", prefix, c("strain", "entity_id", "additional_id", "logFC", "FDR", "is_significant"))
    pr_expect(nrow(d), if (identical(prefix, "GC-MS")) "sd10_gc" else "sd10_lc")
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
    d <- d[!is.na(d$Entity_id) & startsWith(d$Entity_id, "EW029_RS"), , drop = FALSE]   # SD7 holds every strain; BPH2900's rows carry the locus prefix EW029_RS
    pr_expect(nrow(d), "sd7_rows")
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
    g <- data.frame(locus = key("locus_tag"), protein = key("protein_id"), gene = key("gene"), product = key("product"), stringsAsFactors = FALSE)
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
    pr_expect(nrow(t), "geo_genes")
    run <- sub(".*?([0-9]{4,}).*", "\\1", names(t), perl = TRUE)
    use <- which(run %in% d$run)
    if (length(use) != nrow(d)) ph_stop("E04")
    pr_expect(length(use), "geo_samples")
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

#' The mapping table: a parquet written from the P3 project's stored mapping; accepted only when its canonical hash equals the run record's mapping_sha256.
pr_mapping <- function() pr_cached("mapping", function() {
    p <- pr_path("mapping")
    if (!grepl("\\.parquet$", p)) ph_stop("E04")
    tab <- as.data.frame(arrow::read_parquet(p), stringsAsFactors = FALSE)
    pr_need(tab, c("strain_accession", "reference_accession_used"))
    got <- utils::getFromNamespace("canonicalReferenceMappingSha256", "MultiScholaR")(tab)
    if (!identical(got, pr_record()[["mapping_sha256"]])) ph_stop("E03")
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
    for (v in PR_METAB) {
        s <- pr_sd10(v$view); m <- pr_maf(v$maf, v$type)
        mt <- pm_match_keys(list(s$hmdb, s$namekey), list(m$meta$hmdb, pm_name_key(m$meta$ident)), c("exact", "second_key"))
        od <- pm_orient(s$lt[mt$io], m$ref[mt$it], abs(s$lt[mt$io]) > 1, min_share = 0.90)   # plan rev 7 (VAL-1151): O-d bar is 90%
        pr_orient_emit(acc, v$omic, "sd10", "O-d", od); pr_env$orient[[paste0("sd10_", v$key)]] <- od$status
    }
    # O-e: the log base of SD10, on the paper's own cholesterol range (pass or fail; the value is not printed)
    rows <- rbind(pr_sd10("GC-MS")[c("namekey", "lt")], pr_sd10("LC-MS")[c("namekey", "lt")])
    sel <- rows$namekey == "cholesterol" & !is.na(rows$lt)
    ok <- any(sel) && all(rows$lt[sel] >= log2(200) & rows$lt[sel] <= log2(1400))
    pp_add(acc, "metabolomics", "sd10", "O-e", "o_e_status", label = if (ok) "pass" else "fail")
    pr_env$orient$sd10_base <- if (ok) "pass" else "fail"
}

#' The orientation outcome of a source: pass or scale lets the source go on (TRUE when scale: the fold-change measures are dropped); few, fail, reversed stop it (E06).
pr_orient_gate <- function(key) {
    st <- pr_env$orient[[key]]
    if (is.null(st) || !st %in% c("pass", "scale")) ph_stop("E06")
    identical(st, "scale")
}

# ---- instrument rows of the public tables (plan 4: I-adj, I-sig, I-crit, I-n) -------------------------------------------------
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
    pp_add(acc, "proteins", "workbook", "I-adj-1", "adj1_missing_p_also", n = nrow(w), estimate = sum(is.na(w$anova_adj) & is.na(w$p)))   # which: rows without Anova.adj that also lack PvalProteins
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

pr_instrument_sd9 <- function(acc) {
    s9 <- pr_sd9(); loc <- pr_wp_locus(); wb <- pr_workbook()$w
    pr_sig_rows(acc, "proteins", "sd9", s9, 105L)
    mt2 <- pm_match_keys(list(unname(loc[pm_strip_version(wb$name)])), list(s9$id), "exact")
    pp_add(acc, "proteins", "sd9", "I-adj-2", "adj2_within_n", n = length(mt2$io), estimate = sum(abs(s9$at[mt2$it] - wb$anova_adj[mt2$io]) <= 1e-6, na.rm = TRUE))
    sp <- pm_spearman(s9$at[mt2$it], wb$anova_adj[mt2$io])
    pp_add(acc, "proteins", "sd9", "I-adj-2", "adj2_spearman", n = sp[["n"]], estimate = sp[["rho"]])
}

pr_instrument_sd10 <- function(acc) {
    for (v in PR_METAB) pr_sig_rows(acc, v$omic, "sd10", pr_sd10(v$view), v$expected_sig)
}

pr_instrument_sd7 <- function(acc) {
    s7 <- pr_sd7()
    pp_add(acc, "rna", "sd7", "I-adj-3", "adj3_equal_n", n = nrow(s7), estimate = sum(abs(s7$at - s7$padj_given) <= 1e-8, na.rm = TRUE))
}

#' The authors' sample count (plan I-n): 12 from the workbook's Design sheet; not_known for SD7 and SD9.
pr_authors_n <- function(acc, omics) {
    if ("rna" %in% omics) pp_add(acc, "rna", "sd7", "I-n", "samples_theirs", label = "not_known")
    if ("metabolomics" %in% omics) pp_add(acc, "metabolomics", "sd10", "I-n", "samples_theirs", label = "not_known")
    if ("proteins" %in% omics) {
        pp_add(acc, "proteins", "sd9", "I-n", "samples_theirs", label = "not_known")
        d <- pr_xlsx(pr_path("workbook"), "Design")
        d <- d[rowSums(!is.na(d)) > 0L, , drop = FALSE]
        pr_expect(nrow(d), "authors_n")
        pp_add(acc, "proteins", "workbook", "I-n", "samples_theirs", estimate = nrow(d))
    }
}

# ---- one source of one omic ------------------------------------------------------------------------------------------------------
pr_guarded <- function(acc, omic, source, fn) {
    r <- tryCatch({ fn(); NULL }, error = function(e) { if (!inherits(e, "parity_error")) ph_log_line("error", e); e })
    if (!is.null(r)) {
        code <- ph_code_of(r)
        if (code %in% c("E01", "E02", "E03", "E07")) stop(r)
        pp_add(acc, omic, source, "E", "omic_status", label = code)
    }
    invisible(NULL)
}

#' The public rows (O rows, I-adj, I-sig, I-crit, I-n): they need no application table and are written in --run and --public alike.
pr_public_rows <- function(acc, omics) {
    if ("proteins" %in% omics) {
        pr_guarded(acc, "proteins", "public", function() pr_orient_proteins(acc))
        pr_guarded(acc, "proteins", "workbook", function() pr_instrument_workbook(acc))
        pr_guarded(acc, "proteins", "sd9", function() pr_instrument_sd9(acc))
    }
    if ("rna" %in% omics) {
        pr_guarded(acc, "rna", "public", function() pr_orient_rna(acc))
        pr_guarded(acc, "rna", "sd7", function() pr_instrument_sd7(acc))
    }
    if ("metabolomics" %in% omics) {
        pr_guarded(acc, "metabolomics", "public", function() pr_orient_metab(acc))
        pr_guarded(acc, "metabolomics", "sd10", function() pr_instrument_sd10(acc))
    }
    if (length(omics)) pr_guarded(acc, omics[[1L]], "public", function() pr_authors_n(acc, omics))
    invisible(NULL)
}

# ---- the application's tables (plan I-app) -------------------------------------------------------------------------------------
pr_formula_ok <- function(f, expect = "~0+group+batch") {   # every ;-separated part must be the expected formula
    parts <- gsub("\\s+", "", unlist(strsplit(paste(unlist(f), collapse = ";"), ";", fixed = TRUE)))
    length(parts) >= 1L && all(parts == expect)
}
pr_contrast_ok <- function(cmp) {
    u <- unique(as.character(cmp))
    length(u) == 1L && !is.na(u) && identical(gsub("group|\\s", "", sub("^[^=]*=", "", u)), "Sera-RPMI")   # Sera_vs_RPMI=groupSera-groupRPMI or groupSera-groupRPMI
}

#' Record and check the application's DA table: hash against the run record, formula and residual df (from the run record or the regeneration's gate file), then the contrast
#' from the table's own `comparison` column; any mismatch stops that omic (E05) before log2fc or p_value is read.
pr_load_app <- function(acc, omic, da_path, formula, dfs, expect_df, hash_name, hash_ok, samples_n, expect_formula = "~0+group+batch",
        cols = c("feature_id", "comparison", "log2fc", "p_value", "p_adjusted_bh")) {
    dfv <- pr_num(dfs)
    f_ok <- length(formula) >= 1L && all(vapply(formula, pr_formula_ok, logical(1), expect = expect_formula))
    d_ok <- is.na(expect_df) || (length(dfv) >= 1L && !anyNA(dfv) && all(dfv == expect_df))
    pr_env$hashes[[hash_name]] <- pg_sha256(da_path)
    pp_add(acc, omic, "app", "I-app", "app_hash_ok", label = if (hash_ok) "pass" else "fail")
    pp_add(acc, omic, "app", "I-app", "app_formula_ok", label = if (f_ok) "pass" else "fail")
    pp_add(acc, omic, "app", "I-app", "app_residual_df", estimate = if (length(dfv) && !is.na(expect_df)) dfv[[1L]] else NA_real_,
        label = if (is.na(expect_df)) "recorded" else if (d_ok) "pass" else "fail")
    pp_add(acc, omic, "app", "I-n", "samples_n", estimate = samples_n)
    if (!(hash_ok && f_ok && d_ok)) ph_stop("E05")
    cmp <- as.data.frame(arrow::read_parquet(da_path, col_select = "comparison"), stringsAsFactors = FALSE)
    pr_need(cmp, "comparison")
    c_ok <- pr_contrast_ok(cmp$comparison)
    pp_add(acc, omic, "app", "I-app", "app_contrast_ok", label = if (c_ok) "pass" else "fail")
    if (!c_ok) ph_stop("E05")
    da <- as.data.frame(arrow::read_parquet(da_path), stringsAsFactors = FALSE)
    pr_need(da, cols)
    da
}

pr_ours_frame <- function(da, ids, lfc = "log2fc", p = "p_value", padj = "p_adjusted_bh") {
    o <- data.frame(id = ids, lo = as.numeric(da[[lfc]]), po = as.numeric(da[[p]]), app = as.numeric(da[[padj]]), stringsAsFactors = FALSE)
    o$ao <- pm_bh(o$po)
    o
}

#' The regeneration against the run record: per-file equality of the named files (plan 8.1 condition 4).
pr_regen <- function(acc, omic, regen, rec, files) {
    if (!length(files) || !all(files %in% rec$file)) ph_stop("E04")
    eq <- vapply(files, function(f) { j <- match(f, regen$file); !is.na(j) && identical(regen$sha256[[j]], rec$sha256[[match(f, rec$file)]]) }, logical(1))
    ok <- all(eq)
    pp_add(acc, omic, "regen", "I-regen", "regen_equal", k = sum(eq), estimate = length(files), label = if (ok) "pass" else "fail")
    if (!ok) ph_stop("E08")
    TRUE
}

#' A regeneration gate file (gate-<omic>.tsv): its hash is the one listed in outputs-sha256.tsv (and in the run record where listed there); returns its formula column
#' and, when need_df, its residual df column.
pr_gate <- function(root, regen, rec, f, need_df = TRUE) {
    p <- file.path(root, f)
    if (!file.exists(p)) ph_stop("E04")
    h <- pg_sha256(p)
    j <- match(f, regen$file)
    if (is.na(j) || !identical(regen$sha256[[j]], h)) ph_stop("E04")
    r <- match(f, rec$file)
    if (!is.na(r) && !identical(rec$sha256[[r]], h)) ph_stop("E08")
    g <- utils::read.delim(p, colClasses = "character", quote = "", comment.char = "", na.strings = character(), stringsAsFactors = FALSE)
    pr_need(g, c("formula_used", if (need_df) "residual_df"))
    if (!nrow(g)) ph_stop("E04")
    list(formula = g$formula_used, df = if (need_df) g$residual_df else NA_character_)
}

#' Match ours with theirs, build the matched table, and write every row of that source. scale TRUE: the fold-change measures are dropped (orientation outcome scale).
pr_build <- function(acc, omic, source, o, t, ko, kt, rows, fam_t, design, look, extra_excluded_ours = 0L, scale = FALSE) {
    mt <- pm_match_keys(ko, kt, c("exact", "second_key")[seq_along(ko)])
    mt$excluded_ours <- mt$excluded_ours + extra_excluded_ours
    M <- data.frame(id = as.character(o$id[mt$io]), lo = o$lo[mt$io], po = o$po[mt$io], ao = o$ao[mt$io], as = o$app[mt$io],
        lt = t$lt[mt$it], at = t$at[mt$it], ord_t = t$ord_t[mt$it], stringsAsFactors = FALSE)
    M <- M[is.finite(M$lo) & is.finite(M$lt), , drop = FALSE]
    pp_source_rows(acc, omic, source, M, rows, sum(!is.na(o$po)), fam_t, nrow(o), nrow(t), mt, design, look, scale = scale)
    invisible(M)
}

pr_cr <- function(id, fc) list(id = id, fc = fc)

#' Group (a), the Isd proteins (plan 6.4, rev 9, VAL-1156; rev 8 VAL-1154): the GFF gene tag matches PR_ISD_TAG (^(isd[A-I]|harA)$) OR the GFF product description matches PR_ISD_PRODUCT (case-insensitive).
#' Annotation text only; no application value is used. The same set is applied to our side and to theirs.
PR_ISD_TAG <- "^(isd[A-I]|harA)$"   # harA is IsdH (EW029_RS08915)
PR_ISD_PRODUCT <- "iron-regulated surface determinant|\\bisd[A-I]\\b|\\bharA\\b"
pr_isd_set <- function(gff) {
    by_tag <- !is.na(gff$gene) & grepl(PR_ISD_TAG, gff$gene)
    by_product <- !is.na(gff$product) & grepl(PR_ISD_PRODUCT, gff$product, ignore.case = TRUE)
    unique(pm_strip_version(gff$protein[by_tag | by_product]))
}

pr_named_proteins <- function(acc, o, w) {
    gff <- pr_gff(); map <- pr_mapping()
    isd <- pr_isd_set(gff)
    purine_up <- pr_purine_uniprot()
    purine <- unique(pm_strip_version(map$strain_accession[!is.na(map$reference_accession_used) & map$reference_accession_used %in% purine_up]))
    ko <- pm_strip_version(o$id); kw <- pm_strip_version(w$name)
    for (g in list(list(id = "a", set = isd, expected = "up"), list(id = "b", set = purine, expected = "down"))) {
        so <- pp_group_side(!is.na(ko) & ko %in% g$set, o$lo, o$po, o$ao)
        st <- pp_group_side(!is.na(kw) & kw %in% g$set, w$lt, w$p, w$at)
        pp_group_rows(acc, "proteins", "workbook", "W-ii", g$id, g$expected, so, st)
    }
}

pr_run_proteins <- function(acc) {
    omic <- "proteins"
    o <- NULL
    pr_guarded(acc, omic, "app", function() {
        rec <- pr_record(); p3 <- pr_path("p3_da")
        da <- pr_load_app(acc, omic, p3, rec[["formula"]], rec[["residual_df"]], 5, "p3_da", identical(pg_sha256(p3), rec[["da_sha256"]]), pr_num(rec[["samples_n"]]))
        o <<- pr_ours_frame(da, pm_first_wp(da$feature_id))
        pg_register(c(da$feature_id, o$id))
    })
    if (is.null(o)) return(invisible(NULL))
    pr_guarded(acc, omic, "workbook", function() {
        scale <- pr_orient_gate("workbook")
        w <- pr_workbook()$w
        t <- data.frame(id = w$name, lt = w$lt, at = w$at, ord_t = w$p, stringsAsFactors = FALSE)
        pr_build(acc, omic, "workbook", o, t, list(o$id, pm_strip_version(o$id)), list(t$id, pm_strip_version(t$id)),
            list(pr_cr("W-i", FALSE), pr_cr("W-ii", TRUE)), sum(!is.na(w$p)), "D-PROT", "L-PROT", scale = scale)
        if (!scale) pr_named_proteins(acc, o, w)
    })
    pr_guarded(acc, omic, "sd9", function() {
        scale <- pr_orient_gate("sd9")
        s9 <- pr_sd9(); loc <- pr_wp_locus()
        key <- pm_strip_version(o$id)
        amb <- sum(!is.na(key) & key %in% names(loc)[is.na(loc)])
        t <- data.frame(id = s9$id, lt = s9$lt, at = s9$at, ord_t = s9$at, stringsAsFactors = FALSE)
        pr_build(acc, omic, "sd9", o, t, list(unname(loc[key])), list(t$id), list(pr_cr("S-i", FALSE), pr_cr("S-ii", TRUE)), NA_real_,
            "D-PROT", "L-PROT", extra_excluded_ours = amb, scale = scale)
    })
}

pr_run_rna <- function(acc, opt) {
    omic <- "rna"
    o <- NULL
    pr_guarded(acc, omic, "app", function() {
        root <- opt[["da-root"]] %||% ph_stop("E04")
        regen <- pr_listing(opt[["regen-sums"]] %||% ph_stop("E04")); rec <- pr_listing(opt[["run-record"]] %||% ph_stop("E04"))
        pr_regen(acc, omic, regen, rec, rec$file[grepl("^integration/transcriptomics/da_[^/]+[.]parquet$", rec$file)])
        gate <- pr_gate(root, regen, rec, "gate-transcriptomics.tsv")
        files <- list.files(file.path(root, "integration", "transcriptomics"), pattern = "^da_.*[.]parquet$")
        if (length(files) != 1L) ph_stop("E04")
        rel <- paste0("integration/transcriptomics/", files)
        j <- match(rel, rec$file)
        if (is.na(j)) ph_stop("E04")
        da_path <- file.path(root, rel)
        da <- pr_load_app(acc, omic, da_path, gate$formula, gate$df, 4, "da_rna", identical(pg_sha256(da_path), rec$sha256[[j]]), nrow(pr_design("arp-transcriptomics-hiseq")))
        o <<- pr_ours_frame(da, as.character(da$feature_id))
        pg_register(da$feature_id)
    })
    if (is.null(o)) return(invisible(NULL))
    pr_guarded(acc, omic, "sd7", function() {
        scale <- pr_orient_gate("sd7")
        s7 <- pr_sd7()
        t <- data.frame(id = s7$id, lt = s7$lt, at = s7$at, ord_t = s7$at, stringsAsFactors = FALSE)
        pr_build(acc, omic, "sd7", o, t, list(o$id), list(t$id), list(pr_cr("R-i", FALSE), pr_cr("R-ii", TRUE)), NA_real_, "D-RNA", "L-RNA", scale = scale)
    })
}

#' The named metabolites (plan 6.4 groups c and d), per side from the view tables: a member is found by its fixed HMDB id first, then by its folded name; one that occurs more than once is excluded.
pr_named_metab <- function(acc, views) {
    groups <- list(list(id = "c", keys = c("cholesterol", "palmiticacid", "oleicacid"), expected = "up"),
                   list(id = "d", keys = c("betaine", "dimethylglycine", "taurine"), expected = NA_character_))
    find <- function(tbl, k) {
        idx <- which(!is.na(tbl$hmdb) & tbl$hmdb == PR_NAMED_HMDB[[k]])
        if (!length(idx)) idx <- which(tbl$namekey == k)
        idx
    }
    avail <- intersect(c("gc", "lc"), names(views)[vapply(views, function(x) !isTRUE(x$scale), logical(1))])   # the views that completed and kept their fold changes (GC-MS first)
    reason <- if (length(avail) < 2L) "view_stopped" else "few_members"
    for (g in groups) {
        side <- function(who) {
            lfc <- numeric(); p <- numeric(); padj <- numeric()
            for (k in g$keys) {
                v <- NA_character_
                for (cand in avail) if (length(find(views[[cand]][[who]], k))) { v <- cand; break }   # GC-MS first, a member once; only the views that are still usable
                if (is.na(v)) next
                tbl <- views[[v]][[who]]
                idx <- find(tbl, k)
                if (length(idx) != 1L) next
                if (who == "o") { lfc <- c(lfc, tbl$lo[idx]); p <- c(p, tbl$po[idx]); padj <- c(padj, tbl$ao[idx]) }
                else { lfc <- c(lfc, tbl$lt[idx]); p <- c(p, tbl$at[idx]); padj <- c(padj, tbl$at[idx]) }
            }
            pp_group_side(rep(TRUE, length(lfc)), lfc, p, padj)
        }
        pp_group_rows(acc, "metabolomics", "sd10", "M-ii", g$id, g$expected, side("o"), side("s"), reason = reason)
    }
}

#' Rule K443M-01: the metabolomics parity runs only when the two DA files, the two features files and the gate file are listed (non-empty) in the regeneration's
#' outputs-sha256.tsv and the DA and features files are listed in the run record. FALSE when anything is missing or unreadable.
pr_metab_available <- function(opt) {
    tryCatch({
        regen <- pr_listing(opt[["regen-sums"]]); rec <- pr_listing(opt[["run-record"]])
        files <- unlist(lapply(PR_METAB, function(v) c(v$da, v$features)))
        listed <- function(l, f) { j <- match(f, l$file); !is.na(j) && nzchar(l$sha256[[j]]) && !identical(l$sha256[[j]], PR_EMPTY_SHA) }
        steps <- file.path(opt[["da-root"]], "steps.log")   # P2's own log: the driver prints this fixed line only when both files were written
        file.exists(steps) && any(grepl("metabolomics DA results: written", readLines(steps, warn = FALSE), fixed = TRUE)) &&
            all(vapply(c(files, PR_METAB_GATE), function(f) listed(regen, f), logical(1))) && all(vapply(files, function(f) listed(rec, f), logical(1)))
    }, error = function(e) FALSE)
}

#' Groups c and d, always written: one stopped or scaled view gives the groups on the other view, not_testable with a reason when fewer than 3 members (plan 6.4, rev 7).
pr_metab_groups <- function(acc, views) pr_guarded(acc, "metabolomics", "sd10", function() pr_named_metab(acc, views))

pr_run_metab <- function(acc, opt) {
    views <- list(); gate <- NULL
    root <- opt[["da-root"]]
    regen <- NULL; rec <- NULL
    pr_guarded(acc, "metabolomics", "regen", function() {
        if (is.null(root)) ph_stop("E04")
        regen <<- pr_listing(opt[["regen-sums"]]); rec <<- pr_listing(opt[["run-record"]])
        pr_regen(acc, "metabolomics", regen, rec, unlist(lapply(PR_METAB, function(v) c(v$da, v$features))))   # the two DA files and the two features files
        gate <<- pr_gate(root, regen, rec, PR_METAB_GATE, need_df = FALSE)
    })
    if (is.null(gate)) return(invisible(NULL))
    for (v in PR_METAB) {
        pr_guarded(acc, v$omic, "sd10", function() {
            da_path <- file.path(root, v$da)
            j <- match(v$da, rec$file)
            da <- pr_load_app(acc, v$omic, da_path, gate$formula, NA_character_, NA_real_, v$hash, identical(pg_sha256(da_path), rec$sha256[[j]]),
                nrow(pr_design(v$type)), expect_formula = "~0+group", cols = c("metabolite_id", "comparison", "logFC", "raw_pvalue", "fdr_value_bh", "assay"))
            if (!identical(unique(as.character(da$assay)), v$view)) ph_stop("E05")
            feat <- as.data.frame(arrow::read_parquet(file.path(root, v$features)), stringsAsFactors = FALSE)
            pr_need(feat, c("feature_id", "display_name"))
            f <- match(as.character(da$metabolite_id), as.character(feat$feature_id))
            if (anyNA(f)) ph_stop("E04")   # every DA row has a features row
            nm <- as.character(da$metabolite_id)
            has <- !is.na(f) & !is.na(feat$display_name[f]) & nzchar(feat$display_name[f])
            nm[has] <- as.character(feat$display_name[f][has])
            hmdb <- rep(NA_character_, nrow(feat))
            for (cn in names(feat)[grepl("hmdb|database_identifier", names(feat), ignore.case = TRUE)]) { h <- pm_hmdb(feat[[cn]]); hmdb <- ifelse(is.na(hmdb), h, hmdb) }
            o <- pr_ours_frame(da, as.character(da$metabolite_id), "logFC", "raw_pvalue", "fdr_value_bh")
            # the recomputed within-view BH (o$ao) decides; the file's fdr_value_bh must agree to 1e-12 (same missing values), else this view stops (E05)
            if (any(is.na(o$ao) != is.na(o$app)) || any(abs(o$ao - o$app) > 1e-12, na.rm = TRUE)) ph_stop("E05")
            o$hmdb <- hmdb[f]; o$namekey <- pm_name_key(nm)
            pg_register(c(feat$feature_id, nm, o$hmdb))
            scale <- pr_orient_gate(paste0("sd10_", v$key))
            if (!identical(pr_env$orient$sd10_base, "pass")) ph_stop("E06")
            s <- pr_sd10(v$view)
            t <- data.frame(id = s$name, lt = s$lt, at = s$at, ord_t = s$at, stringsAsFactors = FALSE)
            pr_build(acc, v$omic, "sd10", o, t, list(o$hmdb, o$namekey), list(s$hmdb, s$namekey), list(pr_cr("M-i", FALSE), pr_cr("M-ii", TRUE)), NA_real_,
                "D-METAB", "L-METAB", scale = scale)
            views[[v$key]] <<- list(o = o, s = s, scale = scale)
        })
    }
    pr_metab_groups(acc, views)
    invisible(NULL)
}

# ---- modes -------------------------------------------------------------------------------------------------------------------------
pr_mode_selftest <- function() {
    unlink(PR_MARK_SELF)
    ok <- st_run(TRUE)
    if (!ok) quit(save = "no", status = 1L)
    file.create(PR_MARK_SELF)
    invisible(TRUE)
}

pr_declared <- function() {
    d <- utils::read.delim(file.path(script_dir, "parity-declaration.tsv"), colClasses = "character", quote = "", comment.char = "", na.strings = character())
    stats::setNames(d$value, d$key)
}

#' The test bed is the BIND plus the amended driver commit plus the parity folder and run-record.tsv only: every path of `git diff --name-status <bind> HEAD` is under the parity folder, is
#' run-record.tsv, or is a file the driver commit changes against the bind and that is identical to the driver commit's copy.
pr_bind_diff <- function(bind, driver) {
    git <- function(...) suppressWarnings(system2("git", c("-C", shQuote(top), ...), stdout = TRUE, stderr = FALSE))
    top <- suppressWarnings(system2("git", c("-C", shQuote(script_dir), "rev-parse", "--show-toplevel"), stdout = TRUE, stderr = FALSE))
    if (!is.null(attr(top, "status")) || length(top) != 1L) return(FALSE)
    out <- git("diff", "--name-status", bind, "HEAD")
    if (!is.null(attr(out, "status")) || !length(out)) return(FALSE)
    drv <- git("diff", "--name-only", bind, driver)
    if (!is.null(attr(drv, "status"))) return(FALSE)
    fields <- strsplit(out, "\t", fixed = TRUE)
    for (f in fields) cat("diff ", f[[1L]], " ", paste(f[-1L], collapse = " "), "\n", sep = "")
    paths <- unlist(lapply(fields, function(f) f[-1L]))
    same_as_driver <- function(p) p %in% drv && length(git("diff", "--name-only", driver, "HEAD", "--", p)) == 0L && is.null(attr(git("diff", "--name-only", driver, "HEAD", "--", p), "status"))
    length(paths) > 0L && all(startsWith(paths, PR_BIND_PREFIX) | paths == "run-record.tsv" | vapply(paths, same_as_driver, logical(1)))
}

pr_mode_check <- function(opt) {
    decl <- pr_declared()
    unlink(PR_MARK_CHECK)
    fail <- 0L
    say <- function(name, ok) {
        word <- if (is.character(ok)) ok else if (isTRUE(ok)) "pass" else "fail"
        cat("check ", name, ": ", word, "\n", sep = "")
        if (identical(word, "fail")) fail <<- fail + 1L
    }
    cat("R ", R.version$major, ".", R.version$minor, "\n", sep = "")
    for (nm in setdiff(names(PR_SCRIPTS), "script_declaration")) {
        f <- file.path(script_dir, PR_SCRIPTS[[nm]])
        want <- unname(decl[paste0("sha256:", PR_SCRIPTS[[nm]])])
        if (is.na(want)) say(nm, "unchecked") else say(nm, file.exists(f) && identical(pg_sha256(f), want))
    }
    if (!is.null(opt[["script-sha256"]])) say("script_expected", identical(pg_sha256(script_path), opt[["script-sha256"]]))
    if (!is.null(opt[["declaration-sha256"]])) say("declaration_expected", identical(pg_sha256(file.path(script_dir, "parity-declaration.tsv")), opt[["declaration-sha256"]]))
    else say("declaration_expected", "unchecked")
    if (!is.null(opt$inputs)) {
        pr_inputs_read(opt$inputs)
        for (nm in pr_env$inputs$name) {
            if (!nm %in% PR_KNOWN_INPUTS) { say(paste0("input_", nm), "unchecked"); next }
            say(paste0("input_", nm), tryCatch({ if (identical(nm, "mapping")) pr_mapping() else pr_path(nm); TRUE }, error = function(e) FALSE))
        }
    }
    if (!is.null(opt$bind)) {
        say("selftest_marker", file.exists(PR_MARK_SELF))
        say("bind_declared", identical(opt$bind, unname(decl["bind_commit"])))
        say("driver_declared", identical(opt$driver, unname(decl["driver_commit"])))
        say("bind_diff", !is.null(opt$driver) && pr_bind_diff(opt$bind, opt$driver))
    }
    cat("CHECK ", if (fail) "fail" else "pass", "\n", sep = "")
    if (fail) quit(save = "no", status = 1L)
    if (!is.null(opt$bind)) file.create(PR_MARK_CHECK)
    invisible(TRUE)
}

#' The hash rows, the guard, the write and the console record. The standard output sink (if any) is removed here, just before GUARD.
pr_write_output <- function(acc, omics, out_dir, out_name, t0) {
    for (nm in names(pr_env$hashes)) if (paste0("hash_", nm) %in% PG_HASH_MEASURES) pp_add(acc, "run", "public", "I-hash", paste0("hash_", nm), hash = pr_env$hashes[[nm]])
    for (nm in names(PR_SCRIPTS)) {
        f <- file.path(script_dir, PR_SCRIPTS[[nm]])
        if (file.exists(f)) pp_add(acc, "run", "public", "I-hash", paste0("hash_", nm), hash = pg_sha256(f))
    }
    tab <- pp_table(acc)
    go_db <- if ("proteins" %in% omics && requireNamespace("GO.db", quietly = TRUE)) as.character(utils::packageVersion("GO.db")) else "none"
    pr_sink_off()
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    out_file <- file.path(out_dir, out_name)
    sha <- tryCatch(pg_write(tab, out_file), parity_error = function(e) {
        cat("GUARD refused ", paste(pg_env$last_problems, collapse = ","), "\n", sep = ""); stop(e)
    })
    cat("GUARD pass\n")
    cat("OUTPUT sha256 ", sha, "\n", sep = "")
    writeLines(readLines(out_file))
    cat("CONDITIONS warnings=", ph_env$warnings, " messages=", ph_env$messages, "\n", sep = "")
    cat("SESSION script_sha256=", pg_sha256(script_path), " output_sha256=", sha, " go_db=", go_db, " wall_seconds=", round(proc.time()[["elapsed"]] - t0), "\n", sep = "")
    invisible(TRUE)
}

pr_mode_run <- function(opt) {
    t0 <- proc.time()[["elapsed"]]
    if (!st_run(FALSE)) ph_stop("E01")
    omics <- pr_omics(opt$omics)
    out_dir <- opt$out %||% ph_stop("E09")
    pr_inputs_read(opt$inputs %||% ph_stop("E09"))
    pr_sink_on(); on.exit(pr_sink_off(), add = TRUE)
    acc <- pp_new()
    shown <- omics
    if ("metabolomics" %in% omics && !pr_metab_available(opt)) {   # rule K443M-01: not run, and nothing else for metabolomics
        shown <- setdiff(omics, "metabolomics")
        pp_add(acc, "metabolomics", "app", "E", "omic_status", label = "not_run")
    }
    pr_public_rows(acc, shown)   # orientation and scale of the public sources, before any application table is opened
    if ("proteins" %in% omics) pr_run_proteins(acc)
    if ("rna" %in% omics) pr_run_rna(acc, opt)
    if ("metabolomics" %in% shown) pr_run_metab(acc, opt)
    pr_write_output(acc, omics, out_dir, sprintf("parity-aggregates-%s.tsv", gsub(",", "-", opt$omics, fixed = TRUE)), t0)
}

#' Public tables only (the dry run): the same loaders, count assertions and rows, no application table, no mapping, no group rows; the same guard writes the file.
pr_mode_public <- function(opt) {
    t0 <- proc.time()[["elapsed"]]
    if (!st_run(FALSE)) ph_stop("E01")
    omics <- pr_omics(opt$omics)
    out_dir <- opt$out %||% ph_stop("E09")
    pr_inputs_read(opt$inputs %||% ph_stop("E09"))
    pr_sink_on(); on.exit(pr_sink_off(), add = TRUE)
    acc <- pp_new()
    pr_public_rows(acc, omics)
    pr_write_output(acc, omics, out_dir, "parity-aggregates-public.tsv", t0)
}

#' Laptop, once: p3_record and the mapping parquet from the P3 project with the package's own readers; prints only fixed codes and hashes.
pr_mode_export_p3 <- function(opt) {
    project <- opt$project %||% ph_stop("E09"); da <- opt$da %||% ph_stop("E09"); out_dir <- opt$out %||% ph_stop("E09")
    rec <- pr_listing(opt[["run-record"]] %||% ph_stop("E09"))
    if (!dir.exists(project) || !file.exists(da)) ph_stop("E04")
    ns <- function(f) utils::getFromNamespace(f, "MultiScholaR")
    stage <- function(w) cat("EXPORT stage ", w, "\n", sep = "", file = stderr())   # fixed words, on standard error (the sink diverts standard output only)
    pr_sink_on(); on.exit(pr_sink_off(), add = TRUE)
    stage("reopen")
    identity <- ns("readSavedStoreIdentity")(file.path(project, ".workflow-entities", "store.json"))
    manager <- ns("newWorkflowStateOwner")(ns("newWorkflowEntityStore")(project, identity$project_id, identity$workflow_id), reopen = TRUE)
    on.exit(ns("closeWorkflowStateOwner")(manager), add = TRUE)
    manager$.context$session_format <- "native_v1"
    manager$.context$reference_states <- TRUE
    stage("mapping")
    mapping <- ns("replayReferenceMapping")(manager)   # refuses unless the stored table matches its recorded canonical hash
    stored <- ns("readReferenceMapping")(manager)
    msha <- stored$record$value[stored$record$field == "mapping_sha256"]
    if (length(msha) != 1L || is.na(msha)) ph_stop("E04")
    rmap <- match("mapping_sha256", rec$file)   # the KIT-443 run record's mapping_sha256 (a row of run-record.tsv): the project must be the one the record describes
    if (is.na(rmap) || !identical(rec$sha256[[rmap]], msha)) ph_stop("E03")
    stage("record")
    arec <- ns("buildWorkflowAnalysisRecord")(manager)
    model <- arec$analyses$differential_abundance$model
    # samples_n: the distinct samples of the design the record holds (the last assay state's design table); NA when the record carries none
    drows <- arec$design$rows; sid <- arec$design$sample_id
    samples_n <- if (!is.null(drows) && is.character(sid) && length(sid) == 1L && !is.na(sid) && sid %in% names(drows)) length(unique(as.character(drows[[sid]]))) else NA_integer_
    stage("residual_df")
    entries <- ns("daResidualDfEntries")(model)
    dfv <- vapply(entries, function(e) as.integer(e$residual_df %||% NA_integer_), integer(1))
    if (!length(dfv) || anyNA(dfv) || length(unique(dfv)) != 1L) ph_stop("E04")
    formula <- paste(unlist(model$formula_used), collapse = " ; ")
    da_sha <- pg_sha256(da)
    stage("da_hash")
    da_norm <- gsub("\\\\", "/", normalizePath(da))
    hit <- which(vapply(rec$file, function(f) identical(da_norm, f) || endsWith(da_norm, paste0("/", f)), logical(1)))
    if (length(hit) != 1L || !identical(rec$sha256[[hit]], da_sha)) ph_stop("E03")   # the DA table is the one the run record lists, matched by its relative path
    stage("parquet")
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    mp <- file.path(out_dir, "mapping.parquet")
    arrow::write_parquet(mapping, mp)
    if (!identical(ns("canonicalReferenceMappingSha256")(as.data.frame(arrow::read_parquet(mp), stringsAsFactors = FALSE)), msha)) { unlink(mp); ph_stop("E07") }
    rp <- file.path(out_dir, "p3-record.tsv")
    utils::write.table(data.frame(key = c("formula", "residual_df", "samples_n", "da_sha256", "mapping_sha256"),
        value = c(formula, as.character(dfv[[1L]]), as.character(samples_n), da_sha, msha), stringsAsFactors = FALSE), rp, sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(data.frame(name = c("p3_da", "p3_record", "mapping"), path = normalizePath(c(da, rp, mp)), sha256 = c(da_sha, pg_sha256(rp), ""), stringsAsFactors = FALSE),
        file.path(out_dir, "inputs-p3.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    pr_sink_off()
    stage("done")
    cat("EXPORT pass p3_record_sha256 ", pg_sha256(rp), " mapping_parquet_sha256 ", pg_sha256(mp), " mapping_sha256 ", msha, " da_sha256 ", da_sha, "\n", sep = "")
    invisible(TRUE)
}

#' Downloads the public inputs the requested omics need by URL, each checked against its pin (three tries; the pin is never relaxed).
pr_mode_fetch <- function(opt) {
    omics <- pr_omics(opt$omics)
    if (identical(opt$gated, "yes") && !(file.exists(PR_MARK_SELF) && file.exists(PR_MARK_CHECK))) ph_stop("E01")
    into <- opt$into %||% ph_stop("E09")
    need <- unique(unlist(PR_NEEDS[omics]))
    dir.create(into, showWarnings = FALSE, recursive = TRUE)
    rows <- list(); state <- "ok"; failed <- character()
    for (nm in intersect(names(PR_URLS), need)) {
        dest <- file.path(into, basename(PR_URLS[[nm]]))
        got <- FALSE; downloaded <- FALSE
        for (try in 1:3) {
            ok <- tryCatch({ curl::curl_download(PR_URLS[[nm]], dest, quiet = TRUE, handle = curl::new_handle(connecttimeout = 30, timeout = 120)); TRUE },
                error = function(e) FALSE)
            downloaded <- downloaded || ok
            if (ok && identical(pg_sha256(dest), PR_PINS[[nm]])) { got <- TRUE; break }
            Sys.sleep(10 * try)
        }
        cat("fetch ", nm, ": ", if (got) "pass" else "fail", "\n", sep = "")
        if (!got) { failed <- c(failed, nm); state <- if (downloaded) "E03" else "E04" }
        rows[[nm]] <- data.frame(name = nm, path = dest, sha256 = PR_PINS[[nm]], stringsAsFactors = FALSE)
    }
    for (nm in intersect(names(PR_CHECKOUT_FILES), need)) {
        if (!file.exists(PR_CHECKOUT_FILES[[nm]])) { cat("fetch ", nm, ": absent\n", sep = ""); next }   # off the runner: the owner lists it in inputs.tsv (runbook)
        rows[[nm]] <- data.frame(name = nm, path = normalizePath(PR_CHECKOUT_FILES[[nm]]), sha256 = PR_PINS[[nm]], stringsAsFactors = FALSE)
    }
    # the inputs file lists the files that passed (a failed file has its `fetch <name>: fail` line); a failed fetch then stops the step (E03 or E04)
    ok_rows <- Filter(function(r) !(r$name %in% failed), rows)
    if (length(ok_rows)) utils::write.table(do.call(rbind, ok_rows), file.path(into, "inputs-public.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (!identical(state, "ok")) ph_stop(state)
    cat("FETCH pass\n")
    invisible(TRUE)
}

pr_mode_finish <- function(opt) {
    for (f in unique(c(opt[["error-log"]] %||% "local-errors.log", "local-errors.log"))) if (file.exists(f)) unlink(f)
    if (!is.null(opt$output) && file.exists(opt$output)) cat("SESSION script_sha256=", pg_sha256(script_path), " output_sha256=", pg_sha256(opt$output), "\n", sep = "")
    cat("FINISH done\n")
    invisible(TRUE)
}

pr_main <- function(args) {
    opt <- pr_flags(args)
    ph_set_log(opt[["error-log"]] %||% "local-errors.log")
    for (f in c("parity-guard.R", "parity-measures.R", "parity-rows.R", "parity-selftest.R")) source(file.path(script_dir, f))
    switch(opt$mode,
        "--self-test" = pr_mode_selftest(),
        "--check" = pr_mode_check(opt),
        "--run" = pr_mode_run(opt),
        "--public" = pr_mode_public(opt),
        "--export-p3" = pr_mode_export_p3(opt),
        "--finish" = pr_mode_finish(opt),
        "--fetch" = pr_mode_fetch(opt),
        ph_stop("E09"))
}

ph_main(function() pr_main(args))

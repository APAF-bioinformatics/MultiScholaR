# KIT-432 Part 1: how does a transcriptomics gene table reach g:Profiler and STRING? One job = one public set (or the
# lifecycle / failure job). Aggregates only: the output holds counts, shares, timings and versions, never a gene list.
# Usage: Rscript eval.R --job <set|lifecycle|failures> --out <dir> --work <dir> --ceiling-min <n>
# Candidates: a g:Profiler (gost, gconvert), b STRING name resolution (the shipped client), c org.*.eg.db, d biomaRt,
# e UniProt ID mapping, f NCBI gene_info, g no conversion (the table's own second column to a and b), h KIT-167 gene-level
# annotation step. The STRING key is read from the environment, used only in request bodies of the shipped client, never printed.

suppressWarnings(suppressMessages({ library(httr2); library(jsonlite) }))
args <- commandArgs(TRUE)
arg <- function(name, default = NULL) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[[i + 1L]] }
JOB <- arg("job"); OUT <- arg("out"); WORK <- arg("work"); CEILING_MIN <- as.numeric(arg("ceiling-min", "60"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE); dir.create(WORK, recursive = TRUE, showWarnings = FALSE)
T0 <- Sys.time(); DEADLINE <- T0 + CEILING_MIN * 60
KEY <- Sys.getenv("STRING_API_KEY", ""); STRING_API <- "https://string-db.org/api/json/"
TAXON_DROPPED <- FALSE; ROWS <- list(); CALLS <- new.env(); FAILS <- list(); CHECKS <- list()
log <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n", sep = " ")
scrub <- function(x) { x <- as.character(x); if (nzchar(KEY)) x <- gsub(KEY, "[removed]", x, fixed = TRUE); x }
count_call <- function(service, n = 1L) assign(service, (if (exists(service, CALLS, inherits = FALSE)) get(service, CALLS) else 0L) + n, CALLS)
check_deadline <- function() if (Sys.time() > DEADLINE) stop(structure(class = c("kit432_ceiling", "error", "condition"), list(message = "runtime ceiling reached", call = NULL)))
write_tsv <- function(df, name) utils::write.table(df, file.path(OUT, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# --- the string client the package ships, sourced as it is (R/utils_integration_enrichment.R) ---
MSR <- new.env()
sys.source(file.path(Sys.getenv("GITHUB_WORKSPACE", "."), "R", "utils_integration_enrichment.R"), envir = MSR)

# --- tally: ids and a named list id -> targets ---
tally <- function(ids, targets) {
  t <- targets[match(ids, names(targets))]
  n <- vapply(t, function(x) length(unique(x[!is.na(x) & nzchar(x)])), 1L)
  c(n_query = length(ids), one = sum(n == 1L), many = sum(n > 1L), none = sum(n == 0L))
}
add_row <- function(set, cand, col, tl = NULL, ambiguity = "", calls = 0L, secs = NA, version = "", state = "ok", note = "") {
  tl <- if (is.null(tl)) c(n_query = NA, one = NA, many = NA, none = NA) else tl
  ROWS[[length(ROWS) + 1L]] <<- data.frame(set = set, candidate = cand, id_column = col, n_query = tl[["n_query"]], one_to_one = tl[["one"]],
    one_to_many = tl[["many"]], none = tl[["none"]], share_one = round(tl[["one"]] / tl[["n_query"]], 4),
    share_many = round(tl[["many"]] / tl[["n_query"]], 4), share_none = round(tl[["none"]] / tl[["n_query"]], 4),
    ambiguity_reported = ambiguity, calls = calls, seconds = round(secs, 1), version = scrub(version), state = state, note = scrub(note))
  write_tsv(do.call(rbind, ROWS), "coverage.tsv")
}
# one candidate arm: runs `expr` (returns list(tl, ambiguity, version, note)); any failure becomes a row with its class, never a stop
arm <- function(set, cand, col, service, expr) {
  before <- if (exists(service, CALLS, inherits = FALSE)) get(service, CALLS) else 0L
  t <- Sys.time()
  res <- tryCatch(list(ok = force(expr)), error = function(e) list(err = e))
  secs <- as.numeric(difftime(Sys.time(), t, units = "secs"))
  calls <- (if (exists(service, CALLS, inherits = FALSE)) get(service, CALLS) else 0L) - before
  if (!is.null(res$err)) {
    st <- if (inherits(res$err, "kit432_ceiling")) "ceiling" else "failed"
    log("%s %s %s: %s (%s)", set, cand, col, st, class(res$err)[[1L]])
    add_row(set, cand, col, calls = calls, secs = secs, state = st, note = paste0(class(res$err)[[1L]], ": ", substr(conditionMessage(res$err), 1, 200)))
  } else {
    r <- res$ok
    log("%s %s %s: one %s many %s none %s of %s (%.0f s)", set, cand, col, r$tl[["one"]], r$tl[["many"]], r$tl[["none"]], r$tl[["n_query"]], secs)
    add_row(set, cand, col, r$tl, r$ambiguity %||% "", calls, secs, r$version %||% "", "ok", r$note %||% "")
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# --- fetch with sha256 ---
fetch <- function(url, dest, sha = NULL, retries = 4L) {
  if (!file.exists(dest)) {
    for (i in seq_len(retries)) {
      check_deadline(); count_call("fetch")
      ok <- tryCatch({ r <- request(url) |> req_user_agent("MultiScholaR-KIT-432") |> req_timeout(900) |> req_retry(max_tries = 2L) |> req_perform(path = dest); TRUE }, error = function(e) FALSE)
      if (ok && file.exists(dest) && file.size(dest) > 0) break
      unlink(dest); Sys.sleep(5 * i)
    }
  }
  if (!file.exists(dest)) stop(structure(class = c("kit432_fetch", "error", "condition"), list(message = paste("fetch failed:", basename(url)), call = NULL)))
  got <- digest_file(dest)
  if (!is.null(sha) && nzchar(sha) && !identical(got, sha)) stop(structure(class = c("kit432_sha", "error", "condition"), list(message = paste("sha256 differs:", basename(dest)), call = NULL)))
  got
}
digest_file <- function(f) strsplit(system2("sha256sum", shQuote(f), stdout = TRUE), " ")[[1L]][[1L]]

# --- the sets: count table (GeneID, GeneName, counts), group, species ---
classify_id <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  cls <- ifelse(grepl("^ENS[A-Z]*G[0-9]{11}\\.[0-9]+$", x), "ensembl_gene_versioned",
    ifelse(grepl("^ENS[A-Z]*G[0-9]{11}$", x), "ensembl_gene",
    ifelse(grepl("^[0-9]+$", x), "entrez",
    ifelse(grepl("^Y[A-P][LR][0-9]{3}[WC](-[A-Z])?$|^Q[0-9]{4}$|^R[0-9]{4}[WC]$|^t[A-Z]\\([A-Z]{3}\\)[A-Z][0-9]?$", x), "yeast_systematic",
    ifelse(grepl("^[A-Z0-9]+_RS[0-9]+$|^[A-Za-z]+[0-9]*_[0-9]{4,6}$", x), "locus_tag",
    ifelse(grepl("^[A-Za-z][A-Za-z0-9._-]*$", x), "symbol_like", "other"))))))
  table(factor(cls, c("ensembl_gene_versioned", "ensembl_gene", "entrez", "yeast_systematic", "locus_tag", "symbol_like", "other")))
}
SETS <- list(
  airway = list(species = "human", org = "hsapiens", taxon = "9606", string = "9606"),
  seqc_gse49712 = list(species = "human", org = "hsapiens", taxon = "9606", string = "9606"),
  quartet = list(species = "human", org = "hsapiens", taxon = "9606", string = "9606"),
  schurch = list(species = "yeast", org = "scerevisiae", taxon = "559292", string = "4932"),
  saureus_bph2900 = list(species = "S. aureus BPH2900", org = "saureus", taxon = "1280", string = "93061"))

load_set <- function(set) {
  if (set == "airway") {
    suppressMessages({ library(airway); library(SummarizedExperiment) }); data("airway", package = "airway")
    se <- get("airway"); cm <- as.matrix(assay(se)); rr <- mcols(rowRanges(se))
    nm <- if ("gene_name" %in% names(rr)) as.character(rr$gene_name) else rep(NA_character_, nrow(cm))
    list(counts = cm, ids = rownames(cm), names = nm, group = as.character(se$dex), block = as.character(se$cell), files = list(airway = as.character(packageVersion("airway"))))
  } else if (set == "seqc_gse49712") {
    f <- file.path(WORK, "GSE49712_HTSeq.txt.gz")
    sha <- fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49712/suppl/GSE49712_HTSeq.txt.gz", f, "140d51760f31753e27f02e4f50dc7a2e88a80304a4fcb83cde08a2cfcc884f57")
    hdr <- strsplit(gsub("\"", "", readLines(gzfile(f), n = 1L)), "\t")[[1L]]
    x <- utils::read.table(gzfile(f), header = FALSE, skip = 1L, sep = "\t", quote = "\"", comment.char = "", stringsAsFactors = FALSE)
    if (ncol(x) != length(hdr) + 1L) stop(sprintf("GSE49712 table has %d columns for %d sample names", ncol(x), length(hdr)))
    cm <- as.matrix(x[, -1L, drop = FALSE]); storage.mode(cm) <- "integer"; colnames(cm) <- hdr; rownames(cm) <- x[[1L]]
    list(counts = cm, ids = rownames(cm), names = rep(NA_character_, nrow(cm)), group = sub("_.*$", "", colnames(cm)), block = NULL, files = list(GSE49712_HTSeq = sha))
  } else if (set == "quartet") {
    f <- file.path(WORK, "OMIX002254-01.csv")
    sha <- fetch("https://download.cncb.ac.cn/OMIX/OMIX002254/OMIX002254-01.csv", f, "1ac780fac4e478a5d5f5681ca0c5f0bc614fc582c1bd2f4611e59a24cda18192")
    d <- utils::read.csv(f, check.names = FALSE, row.names = 1)
    cm <- as.matrix(d); grp <- sub("^.*_(D5|D6|F7|M8)_[0-9]+$", "\\1", colnames(cm))
    list(counts = cm, ids = rownames(cm), names = rep(NA_character_, nrow(cm)), group = grp, block = NULL, files = list(OMIX002254 = sha))
  } else if (set == "schurch") {
    base <- "https://raw.githubusercontent.com/bartongroup/profDGE48/5ff79149b1eb06629f6dea059c586ebd34086106"
    shas <- c(
      WT = fetch(paste0(base, "/Preprocessed_data/WT_countdata.tar.gz"), file.path(WORK, "WT.tar.gz"), "11b33cf3fb8bd9b7c229c81ec00f3ab502f61a1715d0f59821b9bc7a7eb625ac"),
      Snf2 = fetch(paste0(base, "/Preprocessed_data/Snf2_countdata.tar.gz"), file.path(WORK, "Snf2.tar.gz"), "8cafcaa7052a760cbec9196605f1e588c58c76f772db064ace599c0bf07d727a"),
      exclude = fetch(paste0(base, "/Bad_replicate_identification/exclude.lst"), file.path(WORK, "exclude.lst"), "57d5e5a7512388b7df2255095b0cb0938438658256262e29b60cd12056214a5e"))
    bad <- sub("\\.bam$", "", readLines(file.path(WORK, "exclude.lst"))); bad <- bad[nzchar(bad)]
    cols <- list(); grp <- character()
    for (g in c("WT", "Snf2")) {
      dd <- file.path(WORK, paste0(g, "_x")); dir.create(dd, showWarnings = FALSE); utils::untar(file.path(WORK, paste0(g, ".tar.gz")), exdir = dd)
      fs <- list.files(dd, recursive = TRUE, full.names = TRUE)
      fs <- fs[!vapply(basename(fs), function(b) any(startsWith(b, bad)), TRUE)]
      for (f in fs) { x <- utils::read.table(f, sep = "\t", quote = "", comment.char = "", col.names = c("g", "n"), colClasses = c("character", "integer")); cols[[basename(f)]] <- stats::setNames(x$n, x$g); grp <- c(grp, g) }
    }
    gene <- Reduce(intersect, lapply(cols, names)); cm <- do.call(cbind, lapply(cols, function(v) v[gene])); rownames(cm) <- gene
    cm <- cm[!grepl("^(no_feature|ambiguous|too_low_aQual|not_aligned|alignment_not_unique|__)", rownames(cm)), , drop = FALSE]
    list(counts = cm, ids = rownames(cm), names = rep(NA_character_, nrow(cm)), group = grp, block = NULL, files = as.list(shas))
  } else if (set == "saureus_bph2900") {
    base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835"
    shas <- c(counts = fetch(paste0(base, "/suppl/GSE152835_gene_counts.txt.gz"), file.path(WORK, "GSE152835_gene_counts.txt.gz")),
      series_matrix = fetch(paste0(base, "/matrix/GSE152835_series_matrix.txt.gz"), file.path(WORK, "GSE152835_series_matrix.txt.gz")))
    d <- utils::read.table(gzfile(file.path(WORK, "GSE152835_gene_counts.txt.gz")), header = TRUE, sep = "\t", quote = "\"", check.names = FALSE, comment.char = "", stringsAsFactors = FALSE)
    cm <- as.matrix(d[, -(1:2)]); storage.mode(cm) <- "integer"
    sm <- readLines(gzfile(file.path(WORK, "GSE152835_series_matrix.txt.gz")))
    lines <- sm[grepl("^!Sample_(title|characteristics_ch1|source_name_ch1)", sm)]
    txt <- tolower(paste(lines, collapse = " "))
    # the group of each sample: RPMI against serum, from the series matrix's sample text (a fallback of one group is recorded)
    sample_cols <- grep("^!Sample_title", sm, value = TRUE)[1L]
    titles <- gsub("\"", "", strsplit(sample_cols, "\t")[[1L]][-1L])
    chars <- lapply(sm[grepl("^!Sample_(characteristics_ch1|source_name_ch1)", sm)], function(l) gsub("\"", "", strsplit(l, "\t")[[1L]][-1L]))
    lab <- tolower(do.call(paste, c(list(titles), chars)))
    g <- ifelse(grepl("rpmi", lab), "RPMI", ifelse(grepl("ser(a|um)", lab), "Sera", NA))
    gmap <- NULL
    if (length(g) == length(titles) && !anyNA(g) && length(unique(g)) == 2L) {
      gsm_cols <- gsub("\"", "", strsplit(grep("^!Sample_geo_accession", sm, value = TRUE)[1L], "\t")[[1L]][-1L])
      run_in_title <- regmatches(titles, regexpr("[0-9]{5}", titles))
      gmap <- if (length(run_in_title) == length(titles)) stats::setNames(g, run_in_title) else NULL
    }
    group <- if (!is.null(gmap) && all(colnames(cm) %in% names(gmap))) unname(gmap[colnames(cm)]) else rep("all", ncol(cm))
    list(counts = cm, ids = as.character(d[[1L]]), names = as.character(d[[2L]]), group = group, block = NULL,
      files = c(as.list(shas), list(group_source = if (identical(unique(group), "all")) "single group (series matrix did not give two groups)" else "series matrix")))
  } else stop("unknown set")
}

tested_set <- function(set, S) {
  suppressMessages(library(edgeR))
  y <- DGEList(counts = S$counts, group = S$group)
  keep <- if (length(unique(S$group)) > 1L) filterByExpr(y, group = S$group) else filterByExpr(y)
  list(keep = keep, y = y)
}

# --- the id table (item 1): from the count table, not the DA table ---
id_table <- function(set, S, keep) {
  one <- function(label, v, nonempty_share = NA_real_, equal_share = NA_real_) { cl <- classify_id(v); data.frame(set = set, rows = length(S$ids), tested_rows = sum(keep), column = label, n_nonempty = sum(!is.na(v) & nzchar(v)),
    share_nonempty = nonempty_share, share_equal_to_geneid = equal_share, as.data.frame(as.list(stats::setNames(as.integer(cl), names(cl))), check.names = FALSE), check.names = FALSE) }
  second <- S$names; share2 <- mean(!is.na(second) & nzchar(second)); same <- mean(!is.na(second) & second == S$ids)
  rbind(one("GeneID (all rows)", S$ids), one("GeneID (tested rows)", S$ids[keep]), one("GeneName (all rows)", second, share2, same))
}

# --- candidates ---
GPROF_VERSION <- function() tryCatch(paste(unlist(gprofiler2::get_version_info()[c("gprofiler_version")]), collapse = " "), error = function(e) "unknown")
cand_gost <- function(ids, org) {
  count_call("gprofiler")
  r <- gprofiler2::gost(query = ids, organism = org, sources = "GO:BP", significant = FALSE, evcodes = FALSE, domain_scope = "annotated", correction_method = "g_SCS")
  if (is.null(r)) stop("gost returned NULL")
  gm <- r$meta$genes_metadata; qm <- if (!is.null(gm$query)) gm$query[[1L]] else NULL
  shape <- function(x) sprintf("%s(%d)", class(x)[[1L]], length(x))
  writeLines(c(paste("meta fields:", paste(names(r$meta), collapse = ",")), paste("genes_metadata fields:", paste(names(gm), collapse = ",")),
    paste("genes_metadata shapes:", paste(names(gm), vapply(gm, shape, ""), sep = "=", collapse = ",")),
    paste("query[[1]] fields:", paste(names(qm), collapse = ",")), paste("lengths:", paste(vapply(qm, length, 1L), collapse = ","))), file.path(OUT, sprintf("gost-meta-fields-%s-%d.txt", org, length(ids))))
  mapping <- qm$mapping; failed <- as.character(unlist(gm$failed)); amb <- gm$ambiguous; dup <- gm$duplicates
  tg <- if (is.list(mapping)) lapply(mapping, as.character) else as.list(mapping)
  amb_names <- names(amb); amb_all <- amb_some <- amb_none <- 0L; amb_note <- ""
  tg2 <- tg
  tryCatch({
    # ambiguous inputs: how many of an input's candidate targets are in the mapping (all, some, none); each counts as one-to-many
    for (a in amb_names) { cands <- as.character(unlist(amb[[a]])); inmap <- sum(cands %in% unlist(tg[a])); if (inmap == length(cands) && length(cands) > 0L) amb_all <- amb_all + 1L else if (inmap > 0L) amb_some <- amb_some + 1L else amb_none <- amb_none + 1L
      tg2[[a]] <- unique(c(tg2[[a]], cands, "AMBIGUOUS")) }
    if (length(amb) > 0L && is.null(amb_names)) amb_note <- "; the ambiguous field has no input names (counted, not assigned)"
  }, error = function(e) amb_note <<- paste0("; ambiguity read failed: ", class(e)[[1L]]))
  list(tl = tally(ids, tg2), ambiguity = sprintf("ambiguous inputs %d (candidate targets all in mapping %d, some %d, none %d); failed %d; duplicates field length %d%s", length(amb), amb_all, amb_some, amb_none, length(failed), length(dup), amb_note),
    version = paste("g:Profiler", GPROF_VERSION(), "gprofiler2", as.character(packageVersion("gprofiler2"))), note = "gost mapping metadata (mapping in query[[1]]; failed, ambiguous, duplicates in genes_metadata)")
}
cand_gconvert <- function(ids, org, target) {
  count_call("gprofiler")
  r <- gprofiler2::gconvert(query = ids, organism = org, target = target, mthreshold = Inf, filter_na = FALSE)
  if (is.null(r)) stop("gconvert returned NULL")
  r$target[r$target %in% c("nan", "N/A", "NA")] <- NA
  tg <- split(as.character(r$target), as.character(r$input))
  list(tl = tally(ids, tg), ambiguity = "rows per input (mthreshold = Inf)", version = paste("g:Profiler", GPROF_VERSION()), note = paste("gconvert target", target))
}
string_resolve <- function(ids, species) {
  if (!nzchar(KEY)) stop("STRING_API_KEY not set")
  opts <- MSR$integrationStringOptions(timeout_seconds = 60, poll_interval_seconds = 5)
  chunks <- split(ids, ceiling(seq_along(ids) / 1000L)); qs <- list(); ss <- list()
  for (i in seq_along(chunks)) {
    check_deadline(); if (i > 1L) Sys.sleep(1); count_call("string")
    rep <- MSR$integrationStringRequest(paste0(STRING_API, "get_string_ids"), list(identifiers = paste(chunks[[i]], collapse = "\r"), species = species, limit = 5L, echo_query = 1L,
      caller_identity = "MultiScholaR", api_key = KEY), opts, KEY)
    rows <- jsonlite::fromJSON(rep$body, simplifyVector = FALSE)
    ok <- vapply(rows, function(r) is.list(r) && length(r$queryItem) == 1L && length(r$stringId) == 1L, TRUE)
    qs[[i]] <- vapply(rows[ok], function(r) as.character(r$queryItem), ""); ss[[i]] <- vapply(rows[ok], function(r) as.character(r$stringId), "")
  }
  split(unlist(ss), unlist(qs))
}
cand_string <- function(ids, species) {
  tg <- string_resolve(ids, species)
  count_call("string_version"); v <- tryCatch({ r <- MSR$integrationStringRequest(paste0(STRING_API, "version"), NULL, MSR$integrationStringOptions(), KEY); r$body }, error = function(e) "unknown")
  list(tl = tally(ids, tg), ambiguity = "up to 5 candidates per input (limit = 5); more than one stringId = one-to-many", version = paste("STRING", gsub("[\r\n]", "", substr(v, 1, 120))), note = "get_string_ids via the shipped client")
}
cand_orgdb <- function(ids, pkg, keytype, column) {
  suppressMessages(library(pkg, character.only = TRUE)); db <- get(pkg)
  r <- suppressMessages(tryCatch(AnnotationDbi::select(db, keys = unique(ids), keytype = keytype, columns = column), error = function(e) if (grepl("None of the keys", conditionMessage(e), fixed = TRUE)) data.frame() else stop(e)))
  tg <- if (nrow(r)) split(as.character(r[[column]]), as.character(r[[keytype]])) else list()
  list(tl = tally(ids, tg), ambiguity = "rows per key", version = paste(pkg, as.character(packageVersion(pkg))), note = sprintf("%s -> %s; installed size %.1f MB", keytype, column, sum(file.info(list.files(system.file(package = pkg), recursive = TRUE, full.names = TRUE))$size) / 1e6))
}
cand_biomart <- function(ids, dataset, filter, attrs, target) {
  suppressMessages(library(biomaRt))
  errs <- character(); mart <- NULL
  for (h in c(NA, "https://www.ensembl.org", "https://useast.ensembl.org", "https://asia.ensembl.org")) {
    count_call("biomart")
    mart <- tryCatch(if (is.na(h)) useEnsembl(biomart = "genes", dataset = dataset) else useEnsembl(biomart = "genes", dataset = dataset, host = h), error = function(e) { errs <<- c(errs, class(e)[[1L]]); NULL })
    if (!is.null(mart)) break
  }
  if (is.null(mart)) stop(paste("no Ensembl site answered (default, www, useast, asia):", paste(unique(errs), collapse = ",")))
  chunks <- split(ids, ceiling(seq_along(ids) / 1000L)); out <- list()
  for (i in seq_along(chunks)) { check_deadline(); count_call("biomart"); out[[i]] <- getBM(attributes = attrs, filters = filter, values = chunks[[i]], mart = mart) }
  r <- do.call(rbind, out); r[[target]][r[[target]] %in% c("", NA)] <- NA
  tg <- split(as.character(r[[target]]), as.character(r[[attrs[[1L]]]]))
  list(tl = tally(ids, tg), ambiguity = "rows per input", version = paste("biomaRt", as.character(packageVersion("biomaRt")), "Ensembl", tryCatch(listEnsembl()$version[1L], error = function(e) "?")), note = paste(filter, "->", target))
}
uniprot_map <- function(ids, from, taxon = NULL) {
  base <- "https://rest.uniprot.org"
  job <- NULL
  for (k in 1:3) {  # idmapping accepts at most 100,000 ids per job; one job per set here
    check_deadline(); count_call("uniprot")
    body <- list(from = from, to = "UniProtKB", ids = paste(ids, collapse = ",")); if (!is.null(taxon)) body$taxId <- taxon
    resp <- request(paste0(base, "/idmapping/run")) |> req_user_agent("MultiScholaR-KIT-432") |> req_body_form(!!!body) |> req_timeout(120) |> req_error(is_error = \(r) FALSE) |> req_perform()
    if (resp_status(resp) < 400) { job <- resp_body_json(resp)$jobId; break }
    if (resp_status(resp) == 400 && !is.null(taxon) && !is.null(body$taxId)) { taxon <- NULL; body$taxId <- NULL; TAXON_DROPPED <<- TRUE; next }
    if (resp_status(resp) == 400) stop(structure(class = c("kit432_uniprot_rejected", "error", "condition"), list(message = paste("idmapping rejected the request: HTTP 400", gsub("[\r\n]+", " ", substr(resp_body_string(resp), 1, 400))), call = NULL)))
    Sys.sleep(10 * k)
  }
  if (is.null(job)) stop("idmapping did not accept the job")
  for (p in 1:120) {
    check_deadline(); Sys.sleep(if (p < 4) 2 else 10); count_call("uniprot")
    st <- request(paste0(base, "/idmapping/status/", job)) |> req_options(followlocation = FALSE) |> req_error(is_error = \(r) FALSE) |> req_timeout(60) |> req_perform()
    if (resp_status(st) %in% c(200L, 303L)) { j <- tryCatch(resp_body_json(st), error = \(e) list()); if (resp_status(st) == 303L || !is.null(j$results) || identical(j$jobStatus, "FINISHED")) break
      if (identical(j$jobStatus, "FAILED")) stop("idmapping job failed") }
  }
  count_call("uniprot")
  res <- request(paste0(base, "/idmapping/uniprotkb/results/stream/", job)) |> req_url_query(format = "tsv", fields = "accession,reviewed") |> req_timeout(600) |> req_error(is_error = \(r) FALSE) |> req_perform()
  if (resp_status(res) >= 400) stop(paste("idmapping results HTTP", resp_status(res)))
  d <- utils::read.delim(text = resp_body_string(res), sep = "\t", quote = "", colClasses = "character", check.names = FALSE)
  d
}
cand_uniprot <- function(ids, from, taxon) {
  d <- uniprot_map(ids, from, taxon)
  tg_all <- split(d$Entry, d$From); tg_rev <- split(d$Entry[d$Reviewed == "reviewed"], d$From[d$Reviewed == "reviewed"])
  list(tl = tally(ids, tg_all), ambiguity = "rows per input in the results (UniProtKB, reviewed and unreviewed)", version = paste("UniProt idmapping", format(Sys.Date())),
    note = sprintf("%s -> UniProtKB; reviewed only: one %d many %d%s", from, tally(ids, tg_rev)[["one"]], tally(ids, tg_rev)[["many"]], if (TAXON_DROPPED) "; taxId rejected, sent without" else ""))
}
cand_uniprot_search <- function(ids, taxon) {
  ok <- grepl("^[A-Za-z0-9_.-]+$", ids); qids <- ids[ok]
  chunks <- split(qids, ceiling(seq_along(qids) / 40L)); rows <- list(); truncated <- 0L
  for (i in seq_along(chunks)) {
    check_deadline(); count_call("uniprot")
    q <- paste0("(", paste0("gene:", chunks[[i]], collapse = " OR "), ")", if (!is.null(taxon)) paste0(" AND (taxonomy_id:", taxon, ")") else "")
    resp <- request("https://rest.uniprot.org/uniprotkb/search") |> req_user_agent("MultiScholaR-KIT-432") |> req_url_query(query = q, format = "tsv", size = 500L, fields = "accession,reviewed,gene_oln,gene_primary,gene_orf,gene_synonym") |>
      req_timeout(120) |> req_retry(max_tries = 3L) |> req_error(is_error = \(r) FALSE) |> req_perform()
    if (resp_status(resp) >= 400) stop(structure(class = c("kit432_uniprot_search", "error", "condition"), list(message = paste("UniProtKB search HTTP", resp_status(resp), gsub("[\r\n]+", " ", substr(resp_body_string(resp), 1, 200))), call = NULL)))
    if (!is.na(resp_header(resp, "link"))) truncated <- truncated + 1L
    txt <- resp_body_string(resp)
    if (nzchar(trimws(txt))) rows[[length(rows) + 1L]] <- utils::read.delim(text = txt, sep = "\t", quote = "", colClasses = "character", check.names = FALSE)
    Sys.sleep(0.2)
  }
  d <- if (length(rows)) do.call(rbind, rows) else data.frame()
  tg <- list()
  if (nrow(d) > 0L) {
    toks <- lapply(seq_len(nrow(d)), function(i) toupper(unique(unlist(strsplit(unlist(d[i, 3:6]), "[[:space:];]+")))))
    long <- data.frame(tok = unlist(toks), entry = rep(d$Entry, lengths(toks)), reviewed = rep(d$Reviewed, lengths(toks)), stringsAsFactors = FALSE)
    long <- long[long$tok %in% toupper(ids), ]
    tg <- split(long$entry, long$tok); names(tg) <- ids[match(names(tg), toupper(ids))]
  }
  list(tl = tally(ids, tg), ambiguity = "entries per input among gene-field matches (UniProtKB, reviewed and unreviewed)", version = paste("UniProtKB search", format(Sys.Date())),
    note = sprintf("gene: field query, 40 ids per request%s; ids with other characters not queried: %d; responses with a next page (not followed): %d", if (!is.null(taxon)) paste0(", taxonomy_id:", taxon) else "", sum(!ok), truncated))
}
ncbi_genes <- function(path_dir, file) {
  dest <- file.path(WORK, file); fetch(paste0("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/", path_dir, "/", file), dest)
  d <- utils::read.delim(gzfile(dest), sep = "\t", quote = "", comment.char = "", colClasses = "character"); d
}
cand_ncbi <- function(ids, d, mode, size_note) {
  names(d)[1:6] <- c("tax_id", "GeneID", "Symbol", "LocusTag", "Synonyms", "dbXrefs")
  tg <- list()
  add <- function(keys, gene) { ok <- !is.na(keys) & keys != "-"; k <- split(gene[ok], keys[ok]); for (n in intersect(names(k), ids)) tg[[n]] <<- c(tg[[n]], k[[n]]) }
  if (mode %in% c("symbol", "symbol+synonyms", "locus")) { add(d$Symbol, d$GeneID); add(d$LocusTag, d$GeneID) }
  if (mode == "symbol+synonyms") { s <- strsplit(d$Synonyms, "|", fixed = TRUE); add(unlist(s), rep(d$GeneID, lengths(s))) }
  if (mode == "ensembl") { x <- regmatches(d$dbXrefs, gregexpr("Ensembl:[A-Za-z0-9_.-]+", d$dbXrefs)); add(sub("^Ensembl:", "", unlist(x)), rep(d$GeneID, lengths(x))) }
  tg <- lapply(tg, unique)
  list(tl = tally(ids, tg), ambiguity = "all matching GeneIDs counted", version = paste("NCBI gene_info", format(Sys.Date())), note = paste(mode, size_note))
}

run_set <- function(set) {
  S0 <- SETS[[set]]; S <- load_set(set); tst <- tested_set(set, S); keep <- tst$keep
  log("%s: %d rows, %d tested (filterByExpr, groups %s)", set, nrow(S$counts), sum(keep), paste(names(table(S$group)), table(S$group), sep = "=", collapse = " "))
  write_tsv(id_table(set, S, keep), "id-types.tsv")
  write_tsv(data.frame(set = set, rows = nrow(S$counts), samples = ncol(S$counts), tested = sum(keep), groups = paste(names(table(S$group)), table(S$group), sep = "=", collapse = ";"),
    inputs = paste(names(S$files), unlist(S$files), sep = "=", collapse = ";")), "set-summary.tsv")
  gid <- unique(S$ids[keep]); gnm <- unique(S$names[keep & !is.na(S$names) & nzchar(S$names) & S$names != S$ids]); has_name <- length(gnm) > 0L
  org <- S0$org
  # a, g: g:Profiler directly on the table's own columns, and gconvert
  arm(set, "a_gost", "GeneID", "gprofiler", cand_gost(gid, org))
  if (has_name) arm(set, "g_gost_second_column", "GeneName", "gprofiler", cand_gost(gnm, org))
  if (org %in% c("hsapiens", "scerevisiae")) {
    arm(set, "a_gconvert_ENSG", "GeneID", "gprofiler", cand_gconvert(gid, org, "ENSG"))
    arm(set, "a_gconvert_UNIPROT", "GeneID", "gprofiler", cand_gconvert(gid, org, "UNIPROTSWISSPROT"))
  }
  # b: STRING name resolution
  arm(set, "b_string", "GeneID", "string", cand_string(gid, S0$string))
  if (has_name) arm(set, "b_string_second_column", "GeneName", "string", cand_string(gnm, S0$string))
  # c: org db
  if (set %in% c("airway", "quartet")) {
    arm(set, "c_orgdb", "GeneID", "orgdb", cand_orgdb(gid, "org.Hs.eg.db", "ENSEMBL", "ENTREZID"))
    arm(set, "c_orgdb_uniprot", "GeneID", "orgdb", cand_orgdb(gid, "org.Hs.eg.db", "ENSEMBL", "UNIPROT"))
  }
  if (set == "seqc_gse49712") { arm(set, "c_orgdb_symbol", "GeneID", "orgdb", cand_orgdb(gid, "org.Hs.eg.db", "SYMBOL", "ENTREZID")); arm(set, "c_orgdb_alias", "GeneID", "orgdb", cand_orgdb(gid, "org.Hs.eg.db", "ALIAS", "ENTREZID")) }
  if (set == "schurch") { arm(set, "c_orgdb", "GeneID", "orgdb", cand_orgdb(gid, "org.Sc.sgd.db", "ORF", "ENTREZID")); arm(set, "c_orgdb_uniprot", "GeneID", "orgdb", cand_orgdb(gid, "org.Sc.sgd.db", "ORF", "UNIPROT")) }
  if (set == "saureus_bph2900") add_row(set, "c_orgdb", "GeneID", calls = 0L, state = "not_available", note = "no org.*.eg.db exists for S. aureus on Bioconductor 3.23 (checked: BiocManager::available('org\\.'))")
  # d: biomaRt
  if (set %in% c("airway", "quartet")) arm(set, "d_biomart", "GeneID", "biomart", cand_biomart(gid, "hsapiens_gene_ensembl", "ensembl_gene_id", c("ensembl_gene_id", "entrezgene_id"), "entrezgene_id"))
  if (set == "seqc_gse49712") arm(set, "d_biomart", "GeneID", "biomart", cand_biomart(gid, "hsapiens_gene_ensembl", "external_gene_name", c("external_gene_name", "entrezgene_id"), "entrezgene_id"))
  if (set == "schurch") arm(set, "d_biomart", "GeneID", "biomart", cand_biomart(gid, "scerevisiae_gene_ensembl", "ensembl_gene_id", c("ensembl_gene_id", "entrezgene_id"), "entrezgene_id"))
  if (set == "saureus_bph2900") arm(set, "d_biomart", "GeneID", "biomart", { suppressMessages(library(biomaRt)); count_call("biomart"); ds <- listDatasets(useEnsembl(biomart = "genes")); stop(sprintf("the Ensembl genes mart lists %d datasets; none is a bacterial strain (Ensembl Bacteria has its own site)", nrow(ds))) })
  # e: UniProt idmapping
  if (set %in% c("airway", "quartet")) arm(set, "e_uniprot", "GeneID", "uniprot", cand_uniprot(gid, "Ensembl", "9606"))
  if (set == "seqc_gse49712") arm(set, "e_uniprot", "GeneID", "uniprot", cand_uniprot(gid, "Gene_Name", "9606"))
  if (set == "schurch") arm(set, "e_uniprot_search_locus", "GeneID", "uniprot", cand_uniprot_search(gid, "559292"))
  if (set == "saureus_bph2900") arm(set, "e_uniprot_search_locus", "GeneID", "uniprot", cand_uniprot_search(gid, "1280"))
  # f: NCBI gene_info
  if (set %in% c("airway", "quartet")) { d <- tryCatch(ncbi_genes("Mammalia", "Homo_sapiens.gene_info.gz"), error = function(e) e); sz <- if (is.data.frame(d)) sprintf("file %.1f MB", file.size(file.path(WORK, "Homo_sapiens.gene_info.gz")) / 1e6) else ""
    arm(set, "f_ncbi_ensembl_xref", "GeneID", "fetch", if (is.data.frame(d)) cand_ncbi(gid, d, "ensembl", sz) else stop(d)) }
  if (set == "seqc_gse49712") { d <- tryCatch(ncbi_genes("Mammalia", "Homo_sapiens.gene_info.gz"), error = function(e) e); sz <- if (is.data.frame(d)) sprintf("file %.1f MB", file.size(file.path(WORK, "Homo_sapiens.gene_info.gz")) / 1e6) else ""
    arm(set, "f_ncbi_symbol", "GeneID", "fetch", if (is.data.frame(d)) cand_ncbi(gid, d, "symbol", sz) else stop(d))
    arm(set, "f_ncbi_symbol_synonyms", "GeneID", "fetch", if (is.data.frame(d)) cand_ncbi(gid, d, "symbol+synonyms", sz) else stop(d)) }
  if (set == "schurch") { d <- tryCatch(ncbi_genes("Fungi", "Saccharomyces_cerevisiae.gene_info.gz"), error = function(e) e); sz <- if (is.data.frame(d)) sprintf("file %.1f MB", file.size(file.path(WORK, "Saccharomyces_cerevisiae.gene_info.gz")) / 1e6) else ""
    arm(set, "f_ncbi_locus", "GeneID", "fetch", if (is.data.frame(d)) cand_ncbi(gid, d, "locus", sz) else stop(d)) }
  if (set == "saureus_bph2900") { d <- tryCatch(ncbi_genes("Archaea_Bacteria", "Staphylococcus_aureus.gene_info.gz"), error = function(e) e); sz <- if (is.data.frame(d)) sprintf("file %.1f MB", file.size(file.path(WORK, "Staphylococcus_aureus.gene_info.gz")) / 1e6) else ""
    arm(set, "f_ncbi_locus", "GeneID", "fetch", if (is.data.frame(d)) cand_ncbi(gid, d, "locus", sz) else stop(d)) }
  # h: KIT-167 gene-level annotation step (genes to protein accessions from the strain's own GFF3), and the supplied-map equivalent
  if (set == "saureus_bph2900") arm(set, "h_kit167_gene_step", "GeneID", "fetch", {
    assign("referenceMappingStatuses", c("no_hit", "below_threshold", "tie", "one_to_one", "many_to_one", "one_way"), envir = MSR)
    sys.source(file.path(Sys.getenv("GITHUB_WORKSPACE", "."), "R", "utils_reference_mapping_texts.R"), envir = MSR)
    sys.source(file.path(Sys.getenv("GITHUB_WORKSPACE", "."), "R", "func_reference_annotation.R"), envir = MSR)
    f <- file.path(WORK, "GSE152835_GCF_900620235.1_BPH2900_genomic.gff.gz"); sha <- fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/GSE152835_GCF_900620235.1_BPH2900_genomic.gff.gz", f)
    r <- MSR$matchStrainGenesToProteins(f, mapping = NULL)
    g <- r$genes; tg <- split(g$protein_accession, g$locus_tag); tg <- lapply(tg, function(x) unlist(strsplit(x[!is.na(x)], "[;,|]")))
    shared <- names(which(table(unlist(tg)) > 1L)); n_on_shared <- sum(vapply(tg[intersect(gid, names(tg))], function(x) any(x %in% shared), TRUE))
    list(tl = tally(gid, tg), ambiguity = sprintf("accessions on several genes in the annotation %s; tested genes whose accession is shared %d", r$counts$accessions_on_several_genes, n_on_shared),
      version = paste("GFF3 sha256", substr(sha, 1, 12)), note = "protein accession per gene from the GFF3; the orthologue step (DIAMOND to a UniProt reference) is not run here")
  })
  # item 3 term counts (descriptive only): airway and schurch, three routes into g:Profiler
  if (set %in% c("airway", "schurch")) term_counts(set, S, tst, S0)
}

term_counts <- function(set, S, tst, S0) {
  suppressMessages(library(edgeR)); y <- tst$y[tst$keep, , keep.lib.sizes = FALSE]; y <- calcNormFactors(y)
  des <- if (set == "airway") model.matrix(~ factor(S$block) + factor(S$group, levels = c("untrt", "trt"))) else model.matrix(~ factor(S$group, levels = c("WT", "Snf2")))
  y <- estimateDisp(y, des); fit <- glmQLFit(y, des); tab <- topTags(glmQLFTest(fit, coef = ncol(des)), n = Inf)$table
  sig <- rownames(tab)[tab$FDR < 0.05 & abs(tab$logFC) >= 1]
  bg <- rownames(tab)
  nm <- stats::setNames(S$names, S$ids)
  count <- function(q, bgq, ns = "", scope = "custom") { count_call("gprofiler"); r <- if (scope == "custom") gprofiler2::gost(query = q, organism = S0$org, sources = "GO:BP", custom_bg = bgq, domain_scope = "custom", numeric_ns = ns, evcodes = FALSE, correction_method = "g_SCS") else
    gprofiler2::gost(query = q, organism = S0$org, sources = "GO:BP", domain_scope = "annotated", numeric_ns = ns, evcodes = FALSE, correction_method = "g_SCS"); if (is.null(r)) 0L else nrow(r$result) }
  amb <- "descriptive only: significant GO:BP terms (g:SCS < 0.05); the one_to_one column holds the term count; a NULL answer from gost (no significant term) is counted as 0"
  tc <- function(route, col, q, b, ns = "") for (scope in c("custom", "annotated")) arm(set, sprintf("term_counts_%s_%s", route, if (scope == "custom") "bg_tested" else "bg_annotated"), col, "gprofiler",
    list(tl = c(n_query = length(q), one = count(q, b, ns, scope), many = NA, none = NA), ambiguity = amb, note = sprintf("significant genes %d (FDR < 0.05, |logFC| >= 1) of %d tested; %d query ids sent", length(sig), length(bg), length(q))))
  tc("geneid_direct", "GeneID", sig, bg)
  if (any(!is.na(nm[sig]) & nm[sig] != names(nm[sig]))) { s2 <- unique(nm[sig]); b2 <- unique(nm[bg]); tc("genename_direct", "GeneName", s2[!is.na(s2)], b2[!is.na(b2)]) }
  pkg <- if (S0$org == "hsapiens") "org.Hs.eg.db" else "org.Sc.sgd.db"; kt <- if (S0$org == "hsapiens") "ENSEMBL" else "ORF"
  suppressMessages(library(pkg, character.only = TRUE)); db <- get(pkg)
  cv <- function(k) { r <- suppressMessages(AnnotationDbi::select(db, keys = k, keytype = kt, columns = "ENTREZID")); u <- split(r$ENTREZID, r[[kt]]); unique(unlist(u[vapply(u, function(x) length(unique(x[!is.na(x)])) == 1L, TRUE)])) }
  tc("orgdb_entrez", "GeneID", cv(sig), cv(bg), "ENTREZGENE_ACC")
}

lifecycle <- function() {
  # one set (schurch), one service (g:Profiler) end to end, then the forced failures of g:Profiler and the shipped STRING client
  set <- "schurch"; S0 <- SETS[[set]]; S <- load_set(set); tst <- tested_set(set, S); keep <- tst$keep
  gid <- unique(S$ids[keep]); write_tsv(id_table(set, S, keep), "id-types.tsv")
  arm(set, "a_gost", "GeneID", "gprofiler", cand_gost(gid, S0$org))
  chk <- function(name, ok, detail = "") { CHECKS[[length(CHECKS) + 1L]] <<- data.frame(check = name, result = if (isTRUE(ok)) "PASS" else "FAIL", detail = scrub(detail)); log("check %s: %s", name, if (isTRUE(ok)) "PASS" else "FAIL") }
  cv <- do.call(rbind, ROWS)
  chk("set loaded and tested genes counted", sum(keep) > 1000 && nrow(S$counts) > sum(keep), sprintf("%d rows, %d tested", nrow(S$counts), sum(keep)))
  chk("g:Profiler arm produced a coverage row with counts", identical(cv$state[1L], "ok") && cv$n_query[1L] == length(gid) && (cv$one_to_one[1L] + cv$one_to_many[1L] + cv$none[1L]) == cv$n_query[1L], paste(cv$one_to_one[1L], cv$one_to_many[1L], cv$none[1L]))
  chk("g:Profiler returned mapping metadata fields", length(list.files(OUT, "^gost-meta-fields-")) > 0L, paste(readLines(list.files(OUT, "^gost-meta-fields-", full.names = TRUE)[[1L]]), collapse = " | "))
  # forced failure 1: g:Profiler base address unreachable
  old <- tryCatch(gprofiler2::get_base_url(), error = function(e) "https://biit.cs.ut.ee/gprofiler")
  gprofiler2::set_base_url("https://unreachable.invalid/gprofiler")
  fres <- tryCatch(suppressWarnings(suppressMessages(gprofiler2::gost(query = gid[1:50], organism = S0$org))), error = function(e) e)
  gprofiler2::set_base_url(old)
  chk("forced g:Profiler failure: no result returned (no stale or partial mapping)", is.null(fres) || inherits(fres, "error"), paste("returned", class(fres)[[1L]]))
  FAILS[[length(FAILS) + 1L]] <<- data.frame(service = "g:Profiler", condition = "base address unreachable", outcome = if (inherits(fres, "error")) paste("error:", class(fres)[[1L]], substr(conditionMessage(fres), 1, 120)) else if (is.null(fres)) "NULL returned, no error raised" else "result returned")
  # forced failure 2: the shipped STRING client against an unreachable host; no key in the refusal
  e2 <- tryCatch(MSR$integrationStringRequest("https://unreachable.invalid/api/json/get_string_ids", list(identifiers = "TP53", species = "9606", api_key = if (nzchar(KEY)) KEY else "FAKEKEY-0123456789"), MSR$integrationStringOptions(timeout_seconds = 5, poll_interval_seconds = 0), if (nzchar(KEY)) KEY else "FAKEKEY-0123456789"), error = function(e) e)
  kk <- if (nzchar(KEY)) KEY else "FAKEKEY-0123456789"
  chk("forced STRING failure: classed refusal, key not in the message", inherits(e2, "integration_enrichment_service_unreachable") && !grepl(kk, paste(conditionMessage(e2), paste(unlist(unclass(e2)), collapse = " ")), fixed = TRUE), paste("class", class(e2)[[1L]]))
  FAILS[[length(FAILS) + 1L]] <<- data.frame(service = "STRING (shipped client)", condition = "host unreachable", outcome = paste("class", class(e2)[[1L]]))
  chk("STRING key present for the full dispatch (value never printed)", nzchar(KEY), if (nzchar(KEY)) "set" else "not set: the b_string arms will be marked failed")
  write_tsv(do.call(rbind, CHECKS), "lifecycle-check.tsv"); write_tsv(do.call(rbind, FAILS), "failure-behaviour.tsv")
  if (any(vapply(CHECKS, function(x) x$result == "FAIL", TRUE))) { writeLines("lifecycle check FAILED", file.path(OUT, "lifecycle-failed.txt")); quit(status = 3L) }
}

failures <- function() {
  # item 4: what the user sees when a service is down or the species unsupported; one forced condition each. Nothing here is a result about coverage.
  add <- function(service, condition, expr) { r <- tryCatch(list(v = suppressWarnings(suppressMessages(force(expr)))), error = function(e) list(e = e)); out <- if (!is.null(r$e)) paste("error:", class(r$e)[[1L]], "|", substr(gsub("[\r\n]+", " ", conditionMessage(r$e)), 1, 160)) else paste("returned", class(r$v)[[1L]], if (is.null(r$v)) "(NULL, no error)" else if (is.data.frame(r$v) || is.list(r$v)) sprintf("length %d", length(r$v)) else ""); FAILS[[length(FAILS) + 1L]] <<- data.frame(service = service, condition = condition, outcome = scrub(out)); log("%s / %s: %s", service, condition, scrub(out)) }
  old <- tryCatch(gprofiler2::get_base_url(), error = function(e) "https://biit.cs.ut.ee/gprofiler")
  gprofiler2::set_base_url("https://unreachable.invalid/gprofiler"); add("g:Profiler gost", "base address unreachable", gprofiler2::gost(query = c("TP53", "BRCA1"), organism = "hsapiens")); add("g:Profiler gconvert", "base address unreachable", gprofiler2::gconvert(query = c("TP53", "BRCA1"), organism = "hsapiens")); gprofiler2::set_base_url(old)
  add("g:Profiler gost", "species not supported (saureus)", gprofiler2::gost(query = c("EW029_RS00005", "dnaA"), organism = "saureus"))
  add("g:Profiler gost", "species code invalid", gprofiler2::gost(query = c("TP53"), organism = "notaspecies"))
  kk <- if (nzchar(KEY)) KEY else "FAKEKEY-0123456789"; opt <- MSR$integrationStringOptions(timeout_seconds = 5, poll_interval_seconds = 0)
  add("STRING shipped client", "host unreachable", MSR$integrationStringRequest("https://unreachable.invalid/api/json/get_string_ids", list(identifiers = "TP53", species = "9606", api_key = kk), opt, kk))
  if (nzchar(KEY)) add("STRING shipped client", "species number not in STRING (999999999)", MSR$integrationStringRequest(paste0(STRING_API, "get_string_ids"), list(identifiers = "TP53", species = "999999999", limit = 1L, echo_query = 1L, caller_identity = "MultiScholaR", api_key = KEY), MSR$integrationStringOptions(timeout_seconds = 30, poll_interval_seconds = 1), KEY))
  if (nzchar(KEY)) add("STRING shipped client", "wrong key (invalid value)", MSR$integrationStringRequest(paste0(STRING_API, "get_string_ids"), list(identifiers = "TP53", species = "9606", limit = 1L, echo_query = 1L, caller_identity = "MultiScholaR", api_key = "invalid-key-for-test"), MSR$integrationStringOptions(timeout_seconds = 30, poll_interval_seconds = 1), "invalid-key-for-test"))
  add("biomaRt", "host unreachable", biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", host = "https://unreachable.invalid"))
  add("biomaRt", "dataset not present", biomaRt::useEnsembl(biomart = "genes", dataset = "no_such_dataset"))
  add("UniProt idmapping", "unknown source database", uniprot_map("TP53", "NoSuchDatabase", "9606"))
  add("UniProt idmapping", "locus tags as the source (Gene_OrderedLocusName)", uniprot_map("YAL001C", "Gene_OrderedLocusName", "559292"))
  add("UniProt idmapping", "host unreachable", request("https://unreachable.invalid/idmapping/run") |> req_timeout(10) |> req_body_form(from = "Gene_Name", to = "UniProtKB", ids = "TP53") |> req_perform())
  add("NCBI gene_info download", "file not at the address", fetch("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Archaea_Bacteria/No_such_species.gene_info.gz", file.path(WORK, "none.gz"), retries = 1L))
  add("org.*.eg.db", "package not installed (org.Mm.eg.db)", library("org.Mm.eg.db", character.only = FALSE))
  add("org.*.eg.db", "key not in the database", { suppressMessages(library(org.Hs.eg.db)); AnnotationDbi::select(org.Hs.eg.db, keys = "NOT_A_GENE_ID_1", keytype = "ENSEMBL", columns = "ENTREZID") })
  # sizes of the offline options (no network beyond the sizes)
  sz <- function(pkg) tryCatch(sprintf("%.1f MB", sum(file.info(list.files(system.file(package = pkg), recursive = TRUE, full.names = TRUE))$size) / 1e6), error = function(e) "?")
  write_tsv(data.frame(item = c("org.Hs.eg.db installed", "org.Sc.sgd.db installed", "AnnotationDbi installed", "biomaRt installed", "gprofiler2 installed"), size = c(sz("org.Hs.eg.db"), sz("org.Sc.sgd.db"), sz("AnnotationDbi"), sz("biomaRt"), sz("gprofiler2"))), "sizes.tsv")
  hd <- function(u) tryCatch({ count_call("fetch"); h <- request(u) |> req_method("HEAD") |> req_timeout(60) |> req_perform(); as.numeric(resp_header(h, "content-length")) / 1e6 }, error = function(e) NA_real_)
  write_tsv(data.frame(file = c("Homo_sapiens.gene_info.gz", "Saccharomyces_cerevisiae.gene_info.gz", "gene2refseq.gz (human and all species)", "gene2accession.gz (all species)"),
    megabytes = c(hd("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"), hd("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Fungi/Saccharomyces_cerevisiae.gene_info.gz"), hd("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2refseq.gz"), hd("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2accession.gz"))), "ncbi-sizes.tsv")
  write_tsv(do.call(rbind, FAILS), "failure-behaviour.tsv")
}

status <- 0L
res <- tryCatch({
  if (JOB == "lifecycle") lifecycle() else if (JOB == "failures") failures() else run_set(JOB)
  "done"
}, error = function(e) { log("job stopped: %s", scrub(conditionMessage(e))); status <<- if (inherits(e, "kit432_ceiling")) 124L else 1L; class(e)[[1L]] })
write_tsv(data.frame(job = JOB, finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), seconds = round(as.numeric(difftime(Sys.time(), T0, units = "secs")), 0), exit_state = res,
  calls = paste(sprintf("%s=%d", ls(CALLS), unlist(mget(ls(CALLS), CALLS))), collapse = ";")), "job-summary.tsv")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
quit(status = status)

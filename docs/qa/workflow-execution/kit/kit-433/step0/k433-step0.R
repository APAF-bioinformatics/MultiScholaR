# KIT-433 Step 0: how many of the public sepsis (S. aureus BPH2900) features reach exactly one STRING 93061
# identifier by Route A (UniProt ID mapping to UniRef90 co-membership with the NCTC 8325 proteome UP000008816)
# and by Route B (the shipped KIT-167 reciprocal-best-hit demo mapping, offline). Measurement script, not package
# code. Usage: Rscript k433-step0.R <lifecycle|full> <verbatim|stripped> <out dir>
# Only aggregates are written (no per-feature table): the run-tests artifact is public.
suppressPackageStartupMessages(library(httr2))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1]]
variant <- args[[2]]
outdir <- args[[3]]
stopifnot(mode %in% c("lifecycle", "full"), variant %in% c("verbatim", "stripped"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

IN <- "docs/qa/workflow-execution/kit/kit-433/step0"
UP <- "https://rest.uniprot.org"
UA <- "MultiScholaR"
POLL_S <- 3
POLL_CAP <- 200L
PACE_S <- 1
SEARCH_PACE_S <- 0.5
CAP_PER_WP <- 20L
CH_KB <- 250L
CH_UPARC <- 1000L
CH_GENE <- 1000L
CH_UREF <- 10000L
T0 <- Sys.time()

S <- new.env()
S$n <- list()
S$sec <- list()
S$failed <- 0L
S$failed_what <- character()
S$rel <- character()
S$probe <- NA

bump <- function(k, by = 1L) S$n[[k]] <- (if (is.null(S$n[[k]])) 0L else S$n[[k]]) + by
fail <- function(what) {
    S$failed <- S$failed + 1L
    S$failed_what <- c(S$failed_what, what)
    cat("FAILED REQUEST:", what, "\n")
}
tick <- function(phase, t) S$sec[[phase]] <- (if (is.null(S$sec[[phase]])) 0 else S$sec[[phase]]) +
    as.numeric(difftime(Sys.time(), t, units = "secs"))

# One HTTP call with up to three tries; 429 and 5xx back off (Retry-After honoured up to 10 s). NULL = failed.
up_call <- function(req, kind) {
    req <- req |> req_user_agent(UA) |> req_error(is_error = function(r) FALSE) |> req_timeout(300)
    for (i in 1:3) {
        bump(paste0("http_", kind))
        resp <- tryCatch(req_perform(req), error = function(e) e)
        wait <- 2^i
        if (!inherits(resp, "error")) {
            rel <- resp_header(resp, "X-UniProt-Release")
            if (!is.null(rel)) S$rel <- c(S$rel, rel)
            if (!(resp_status(resp) %in% c(429L, 500L, 502L, 503L, 504L))) return(resp)
            ra <- suppressWarnings(as.numeric(resp_header(resp, "Retry-After")))
            if (length(ra) == 1L && !is.na(ra)) wait <- min(ra, 10)
        }
        Sys.sleep(wait)
    }
    NULL
}

parse_tsv <- function(txt) {
    empty <- data.frame(from = character(), v1 = character(), v2 = character(), stringsAsFactors = FALSE)
    if (!nzchar(trimws(txt))) return(empty)
    d <- utils::read.delim(text = txt, header = TRUE, sep = "\t", quote = "", colClasses = "character",
        check.names = FALSE, na.strings = character(0), stringsAsFactors = FALSE)
    if (!nrow(d)) return(empty)
    data.frame(from = d[[1]], v1 = d[[2]], v2 = if (ncol(d) >= 3L) d[[3]] else NA_character_,
        stringsAsFactors = FALSE)
}

# One ID-mapping job: submit, poll (POLL_S, at most POLL_CAP polls), stream the result as TSV. NULL = failed.
run_job1 <- function(ids, from, to, db, fields, taxid = NULL, phase = "job") {
    t <- Sys.time()
    on.exit(tick(phase, t))
    body <- list(ids = paste(ids, collapse = ","), from = from, to = to)
    if (!is.null(taxid)) body$taxId <- as.character(taxid)
    req <- do.call(req_body_form, c(list(request(paste0(UP, "/idmapping/run"))), body))
    resp <- up_call(req, "submit")
    if (is.null(resp) || resp_status(resp) != 200L) {
        fail(paste0(phase, ": submit status ", if (is.null(resp)) "none" else resp_status(resp)))
        return(NULL)
    }
    bump("jobs")
    job <- resp_body_json(resp)$jobId
    done <- FALSE
    for (p in seq_len(POLL_CAP)) {
        Sys.sleep(POLL_S)
        bump("polls")
        r <- up_call(request(paste0(UP, "/idmapping/status/", job)) |> req_options(followlocation = FALSE), "poll")
        if (is.null(r)) break
        if (resp_status(r) == 303L) { done <- TRUE; break }
        js <- tryCatch(resp_body_json(r)$jobStatus, error = function(e) NA_character_)
        if (identical(js, "FINISHED")) { done <- TRUE; break }
        if (!(js %in% c("NEW", "RUNNING"))) {
            fail(paste0(phase, ": job status ", js))
            cat("status body:", substr(resp_body_string(r), 1, 600), "\n")
            return(NULL)
        }
    }
    if (!done) { fail(paste0(phase, ": poll cap reached")); return(NULL) }
    url <- paste0(UP, "/idmapping/", db, "/results/stream/", job)
    r <- up_call(request(url) |> req_url_query(format = "tsv", fields = fields), "stream")
    if (is.null(r) || resp_status(r) != 200L) {
        fail(paste0(phase, ": stream status ", if (is.null(r)) "none" else resp_status(r)))
        return(NULL)
    }
    bump("streams")
    txt <- resp_body_string(r)
    if (phase == "diag") cat("diag body:", substr(gsub("\n", " | ", txt), 1, 400), "\n")
    parse_tsv(txt)
}

# a backend ERROR (UniProt code 50: TLS handshake, 503 from the mapping back end) is retried as a new job, at most 3 submissions
run_job <- function(ids, from, to, db, fields, taxid = NULL, phase = "job") {
    for (i in 1:3) {
        n_fail <- S$failed
        r <- run_job1(ids, from, to, db, fields, taxid, phase)
        if (!is.null(r)) {
            cat("job", phase, "ids", length(ids), "rows", nrow(r), "try", i, "\n")
            if (i > 1L) { S$failed <- n_fail; S$failed_what <- head(S$failed_what, n_fail) }
            return(r)
        }
        Sys.sleep(10)
    }
    NULL
}

map_chunks <- function(ids, size, from, to, db, fields, taxid = NULL, phase = "job") {
    ids <- unique(as.character(ids[!is.na(ids) & nzchar(ids)]))
    res <- list()
    failed <- character()
    for (ch in split(ids, ceiling(seq_along(ids) / size))) {
        r <- run_job(ch, from, to, db, fields, taxid, phase)
        if (is.null(r)) failed <- c(failed, ch) else res[[length(res) + 1L]] <- r
        Sys.sleep(PACE_S)
    }
    list(df = if (length(res)) do.call(rbind, res) else parse_tsv(""), failed = failed, n_ids = length(ids))
}

uniref_search <- function(upi) {
    t <- Sys.time()
    on.exit(tick("uniref_search", t))
    req <- request(paste0(UP, "/uniref/search")) |>
        req_url_query(query = sprintf("(uniparc:%s) AND (identity:0.9)", upi), fields = "id", format = "tsv", size = 50)
    r <- up_call(req, "search")
    Sys.sleep(SEARCH_PACE_S)
    if (is.null(r) || resp_status(r) != 200L) {
        fail(paste0("uniref_search: status ", if (is.null(r)) "none" else resp_status(r)))
        return(NULL)
    }
    bump("searches")
    d <- parse_tsv(resp_body_string(r))
    unique(d$from)
}

# ---- inputs (identifiers only) ----
prot <- utils::read.delim(file.path(IN, "k433_step0_proteomics_ids.tsv"), colClasses = "character")
trx <- utils::read.delim(file.path(IN, "k433_step0_transcriptomics_ids.tsv"), colClasses = "character",
    na.strings = character(0))
xref <- utils::read.delim("inst/extdata/reference_mapping/references/UP000008816_xref.tsv", quote = "",
    colClasses = "character", na.strings = character(0))
ref_accs <- xref$Entry
xref_sid <- lapply(strsplit(xref$STRING, ";", fixed = TRUE), function(x) x[nzchar(x)])
names(xref_sid) <- xref$Entry
demo <- utils::read.delim(gzfile("inst/extdata/reference_mapping/demo/BPH2900.tsv.gz"), quote = "",
    colClasses = "character", na.strings = "NA")

vid <- function(x) if (variant == "stripped") sub("\\.[0-9]+$", "", x) else x
oid <- function(x) if (variant == "stripped") x else sub("\\.[0-9]+$", "", x)

prot_tok <- strsplit(prot$protein_group, ";", fixed = TRUE)
prot_first <- vapply(prot_tok, function(x) x[[1]], character(1))
trx_wp <- trx$wp_accession
if (mode == "lifecycle") {
    sel <- seq_len(20)
    prot <- prot[sel, , drop = FALSE]; prot_tok <- prot_tok[sel]; prot_first <- prot_first[sel]
    trx <- trx[sel, , drop = FALSE]; trx_wp <- trx_wp[sel]
}
U <- sort(unique(c(unlist(prot_tok), trx_wp[nzchar(trx_wp)])))
cat("mode", mode, "variant", variant, "proteomics features", nrow(prot), "transcriptomics genes", nrow(trx),
    "unique WP_ (universe)", length(U), "\n")

# ---- lifecycle diagnostics: what each source form and target returns for three identifiers (raw, no chain) ----
if (mode == "lifecycle") {
    p3 <- head(U, 3L)
    for (form in list(p3, sub("\\.[0-9]+$", "", p3))) {
        for (to in c("UniProtKB", "UniParc")) {
            r <- run_job(form, "RefSeq_Protein", to, if (to == "UniParc") "uniparc" else "uniprotkb",
                if (to == "UniParc") "upi" else "accession", phase = "diag")
            cat("diag", form[[1]], to, "rows", if (is.null(r)) NA else nrow(r), "\n")
        }
    }
    d38 <- run_job(vid(U), "RefSeq_Protein", "UniProtKB", "uniprotkb", "accession,reviewed", phase = "diag")
    cat("diag all", length(U), "ids rows", if (is.null(d38)) NA else nrow(d38), "\n")
    S$failed <- 0L; S$failed_what <- character()
}

# ---- Route A ----
# Hop 1: WP_ to UniProtKB (accession and reviewed flag), WP_ to UniParc (for those with no UniProtKB entry).
h1 <- map_chunks(vid(U), CH_KB, "RefSeq_Protein", "UniProtKB", "uniprotkb", "accession,reviewed", phase = "hop1_uniprotkb")
h1p <- map_chunks(vid(U), CH_UPARC, "RefSeq_Protein", "UniParc", "uniparc", "upi", phase = "hop1_uniparc")
# The other WP_ variant is recorded only: hop 1 to UniProtKB, no further hops.
h1o <- map_chunks(oid(U), CH_KB, "RefSeq_Protein", "UniProtKB", "uniprotkb", "accession", phase = "hop1_other_variant")
other_variant_hit <- length(unique(h1o$df$from))

# Reduction of the accessions per WP_ (reviewed first, then accession order, at most CAP_PER_WP)
d1 <- h1$df
d1 <- d1[order(d1$from, d1$v2 != "reviewed", d1$v1), , drop = FALSE]
kb_by_wp <- split(d1$v1, d1$from)
kb_n_all <- vapply(kb_by_wp, length, integer(1))
kb_red <- lapply(kb_by_wp, function(a) head(unique(a), CAP_PER_WP))
upi_by_wp <- split(h1p$df$v1, h1p$df$from)

# Hop 2: accessions to UniRef90 (reduced set), and the reference proteome's accessions to UniRef90 (one job)
acc2 <- unique(unlist(kb_red, use.names = FALSE))
h2 <- map_chunks(acc2, CH_UREF, "UniProtKB_AC-ID", "UniRef90", "uniref", "id", phase = "hop2_uniref90")
href <- map_chunks(ref_accs, 5000L, "UniProtKB_AC-ID", "UniRef90", "uniref", "id", phase = "reference_uniref90")
if (length(href$failed)) {
    cat("reference side failed: all Route A classes are request_failed\n")
}
cl_by_acc <- split(h2$df$v1, h2$df$from)
ref_by_cl <- split(href$df$from, href$df$v1)

# UniParc-only WP_ (no UniProtKB entry, not in a failed chunk): UniRef search by UPI
no_kb <- setdiff(vid(U), c(names(kb_by_wp), h1$failed))
uparc_only <- no_kb[no_kb %in% names(upi_by_wp)]
upis <- sort(unique(unlist(upi_by_wp[uparc_only], use.names = FALSE)))
if (mode == "lifecycle") upis <- unique(c(head(unlist(upi_by_wp), 3L), upis))
srch <- lapply(upis, uniref_search)
names(srch) <- upis

wp_a <- do.call(rbind, lapply(U, function(w) {
    k <- vid(w)
    cls <- NA_character_; mem <- NA_character_; sid <- NA_character_; ncl <- NA_integer_
    if (length(href$failed)) cls <- "request_failed"
    else if (k %in% h1$failed) cls <- "request_failed"
    else if (k %in% names(kb_red)) {
        a <- kb_red[[k]]
        if (any(a %in% h2$failed)) cls <- "request_failed"
        cl <- unique(unlist(cl_by_acc[a], use.names = FALSE))
        ncl <- length(cl)
    } else if (k %in% h1p$failed) cls <- "request_failed"
    else if (k %in% names(upi_by_wp)) {
        u <- unique(upi_by_wp[[k]])
        sr <- srch[u]
        if (any(vapply(sr, is.null, logical(1)))) cls <- "request_failed"
        cl <- unique(unlist(sr, use.names = FALSE))
        ncl <- length(cl)
    } else cls <- "unresolved_no_uniprot"
    if (is.na(cls)) {
        m <- unique(unlist(ref_by_cl[cl], use.names = FALSE))
        if (ncl == 0L) cls <- "unresolved_no_cluster"
        else if (length(m) == 0L) cls <- "unresolved_no_member"
        else if (length(m) > 1L) cls <- "ambiguous_cluster"
        else {
            mem <- m
            s <- xref_sid[[m]]
            if (length(s) == 0L) cls <- "unresolved_no_string"
            else if (length(s) > 1L) cls <- "ambiguous_string"
            else { cls <- "resolved"; sid <- s }
        }
    }
    data.frame(wp = w, cls = cls, member = mem, sid = sid, stringsAsFactors = FALSE)
}))
rownames(wp_a) <- wp_a$wp

# ---- Route B (offline) ----
dkey <- vid(demo$strain_accession)
wp_b <- do.call(rbind, lapply(U, function(w) {
    i <- match(vid(w), dkey)
    cls <- "unresolved_not_in_demo"; mem <- NA_character_; sid <- NA_character_
    if (!is.na(i)) {
        st <- demo$map_status[i]
        if (st != "one_to_one") cls <- paste0("unresolved_", st)
        else if (is.na(demo$reference_string_id[i])) cls <- "unresolved_no_string"
        else {
            mem <- demo$reference_accession_used[i]
            n <- length(xref_sid[[mem]])
            if (n > 1L) cls <- "ambiguous_string" else { cls <- "resolved"; sid <- demo$reference_string_id[i] }
        }
    }
    data.frame(wp = w, cls = cls, member = mem, sid = sid, stringsAsFactors = FALSE)
}))
rownames(wp_b) <- wp_b$wp

# ---- features: classes and coverage ----
feat_class <- function(tab, omic) {
    if (omic == "proteomics") tab[prot_first, , drop = FALSE]
    else {
        out <- tab[ifelse(nzchar(trx_wp), trx_wp, NA_character_), , drop = FALSE]
        out$cls[!nzchar(trx_wp)] <- "unresolved_no_wp"
        out$sid[!nzchar(trx_wp)] <- NA_character_
        out$member[!nzchar(trx_wp)] <- NA_character_
        out
    }
}
FT <- list(A_proteomics = feat_class(wp_a, "proteomics"), A_transcriptomics = feat_class(wp_a, "transcriptomics"),
    B_proteomics = feat_class(wp_b, "proteomics"), B_transcriptomics = feat_class(wp_b, "transcriptomics"))
cov_rows <- list()
sum_rows <- list()
for (nm in names(FT)) {
    f <- FT[[nm]]
    tb <- table(f$cls)
    for (k in names(tb)) cov_rows[[length(cov_rows) + 1L]] <- data.frame(route = sub("_.*", "", nm),
        omic = sub("^[AB]_", "", nm), class = k, features = as.integer(tb[[k]]), stringsAsFactors = FALSE)
    n <- nrow(f)
    res <- sum(f$cls == "resolved")
    amb <- sum(f$cls %in% c("ambiguous_cluster", "ambiguous_string"))
    ids <- f$sid[f$cls == "resolved"]
    m2o <- table(ids)
    sum_rows[[length(sum_rows) + 1L]] <- data.frame(route = sub("_.*", "", nm), omic = sub("^[AB]_", "", nm),
        features = n, resolved = res, ambiguous = amb, ambiguous_cluster_hop = sum(f$cls == "ambiguous_cluster"),
        ambiguous_string_hop = sum(f$cls == "ambiguous_string"), request_failed = sum(f$cls == "request_failed"),
        unresolved = n - res - amb - sum(f$cls == "request_failed"),
        coverage = round(res / n, 4), ambiguity_share = round(amb / max(res + amb, 1L), 4),
        unique_string_ids = length(unique(ids)), many_to_one_ids = sum(m2o > 1L),
        many_to_one_features = sum(m2o[m2o > 1L]), stringsAsFactors = FALSE)
}
cov <- do.call(rbind, cov_rows)
summ <- do.call(rbind, sum_rows)

# ---- concordance (diagnostic against an unvalidated reference) ----
both <- wp_a$cls == "resolved" & wp_b$cls == "resolved"
conc <- list(
    wp_both_resolved = sum(both),
    wp_same_member = sum(both & wp_a$member == wp_b$member, na.rm = TRUE),
    wp_same_string = sum(both & wp_a$sid == wp_b$sid, na.rm = TRUE),
    wp_A_only = sum(wp_a$cls == "resolved" & wp_b$cls != "resolved"),
    wp_B_only = sum(wp_a$cls != "resolved" & wp_b$cls == "resolved"))
for (omic in c("proteomics", "transcriptomics")) {
    a <- FT[[paste0("A_", omic)]]; b <- FT[[paste0("B_", omic)]]
    bo <- a$cls == "resolved" & b$cls == "resolved"
    conc[[paste0("feat_", omic, "_both_resolved")]] <- sum(bo)
    conc[[paste0("feat_", omic, "_same_string")]] <- sum(bo & a$sid == b$sid, na.rm = TRUE)
    conc[[paste0("feat_", omic, "_A_only")]] <- sum(a$cls == "resolved" & b$cls != "resolved")
    conc[[paste0("feat_", omic, "_B_only")]] <- sum(a$cls != "resolved" & b$cls == "resolved")
}
# gene and its protein (transcriptomics genes whose WP_ is a proteomics feature): same by construction when both go through the WP_
gp <- !is.na(match(trx_wp, prot_first)) & nzchar(trx_wp)
for (r in c("A", "B")) {
    t <- FT[[paste0(r, "_transcriptomics")]][gp, , drop = FALSE]
    p <- FT[[paste0(r, "_proteomics")]][match(trx_wp[gp], prot_first), , drop = FALSE]
    both_r <- t$cls == "resolved" & p$cls == "resolved"
    conc[[paste0("gene_protein_", r, "_pairs")]] <- sum(gp)
    conc[[paste0("gene_protein_", r, "_both_resolved")]] <- sum(both_r)
    conc[[paste0("gene_protein_", r, "_same_string")]] <- sum(both_r & t$sid == p$sid, na.rm = TRUE)
}
# protein groups with several tokens: all tokens resolved to the same STRING id, or differ (Route A)
multi <- which(lengths(prot_tok) > 1L)
conc$protein_groups_multi_token <- length(multi)
conc$protein_groups_multi_all_resolved_same <- sum(vapply(multi, function(i) {
    s <- wp_a[prot_tok[[i]], "sid"]; all(!is.na(s)) && length(unique(s)) == 1L }, logical(1)))
conc$protein_groups_multi_differ_or_unresolved <- length(multi) - conc$protein_groups_multi_all_resolved_same

# locus tags: the direct UniProt lookup (recorded only)
gene_job <- map_chunks(trx$locus_tag, CH_GENE, "Gene_Name", "UniProtKB", "uniprotkb", "accession", taxid = 1280,
    phase = "locus_tag_lookup")
conc$locus_tags_queried <- length(unique(trx$locus_tag))
conc$locus_tags_with_uniprotkb_hit <- length(unique(gene_job$df$from))

# the shipped xref STRING ids checked on a sample against STRING (keyless; get_string_ids, limit 5, exact match)
ids_a <- sort(unique(wp_a$sid[wp_a$cls == "resolved"]))
set.seed(433)
smp <- if (length(ids_a) > 100L) sort(sample(ids_a, 100L)) else ids_a
string_ok <- NA_integer_; string_n <- length(smp); string_failed <- 0L
if (length(smp)) {
    string_ok <- 0L
    for (ch in split(smp, ceiling(seq_along(smp) / 50L))) {
        r <- tryCatch(
            request("https://string-db.org/api/tsv/get_string_ids") |> req_user_agent(UA) |>
                req_error(is_error = function(r) FALSE) |> req_timeout(120) |>
                req_url_query(identifiers = paste(ch, collapse = "\r"), species = 93061, limit = 5,
                    echo_query = 1, caller_identity = "MultiScholaR") |> req_perform(),
            error = function(e) NULL)
        bump("http_string")
        if (is.null(r) || resp_status(r) != 200L) { string_failed <- string_failed + 1L; next }
        d <- utils::read.delim(text = resp_body_string(r), quote = "", colClasses = "character",
            na.strings = character(0))
        string_ok <- string_ok + sum(ch %in% d$stringId)
        Sys.sleep(3)
    }
}

# ---- volume and run record ----
vol <- list(wp_universe = length(U), wp_with_uniprotkb = length(kb_by_wp),
    wp_with_uniparc_only = length(uparc_only), wp_with_neither = length(setdiff(no_kb, names(upi_by_wp))),
    accessions_total = sum(kb_n_all), accessions_median_per_wp = if (length(kb_n_all)) median(kb_n_all) else NA,
    accessions_max_per_wp = if (length(kb_n_all)) max(kb_n_all) else NA,
    wp_capped = sum(kb_n_all > CAP_PER_WP), accessions_sent_hop2 = length(acc2),
    wp_accessions_in_more_than_one_cluster = sum(vapply(names(kb_red), function(k) {
        length(unique(unlist(cl_by_acc[kb_red[[k]]], use.names = FALSE))) > 1L }, logical(1))),
    wp_accession_is_reference = sum(vapply(kb_by_wp, function(a) any(a %in% ref_accs), logical(1))),
    other_variant_wp_with_uniprotkb = other_variant_hit,
    reference_accessions = length(ref_accs), reference_with_cluster = length(unique(href$df$from)),
    reference_clusters = length(ref_by_cl), clusters_with_several_reference_members = sum(lengths(ref_by_cl) > 1L),
    uniref_searches = length(upis), string_sample = string_n, string_sample_exact_match = string_ok,
    string_requests_failed = string_failed)
rel <- unique(S$rel)
calls <- c(S$n, list(jobs_total = S$n$jobs, failed_requests = S$failed, uniprot_releases = paste(rel, collapse = ","),
    release_changed = length(rel) > 1L, wall_seconds = round(as.numeric(difftime(Sys.time(), T0, units = "secs")))))
wr <- function(x, f) utils::write.table(data.frame(item = names(x), value = vapply(x, function(v) as.character(v)[1], character(1))),
    file.path(outdir, f), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(cov, file.path(outdir, "coverage-classes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(summ, file.path(outdir, "coverage-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
wr(conc, "concordance.tsv"); wr(vol, "volume.tsv"); wr(calls, "calls.tsv")
wr(S$sec, "seconds-by-phase.tsv")
if (mode == "lifecycle") {
    # failure probe: an invalid source database must come back as an HTTP error that this instrument observes
    pr <- up_call(do.call(req_body_form, c(list(request(paste0(UP, "/idmapping/run"))),
        list(ids = "P12345", from = "NoSuchDatabase", to = "UniRef90"))), "probe")
    S$probe <- if (is.null(pr)) NA_integer_ else resp_status(pr)
    wr(list(failure_probe_http_status = S$probe), "lifecycle-probe.tsv")
}
cat("\n== coverage summary ==\n"); print(summ, row.names = FALSE)
cat("\n== concordance ==\n"); str(conc)
cat("\n== volume ==\n"); str(vol)
cat("\n== calls ==\n"); str(calls)
cat("failed requests:", S$failed, "\n")
quit(status = if (S$failed > 0L) 1L else 0L)

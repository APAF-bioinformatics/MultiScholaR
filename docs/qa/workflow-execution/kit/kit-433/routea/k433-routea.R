# KIT-433 Route A, measured with the package's UniProt client (R/utils_uniprot_client.R): how many of the public
# sepsis (S. aureus BPH2900) features reach exactly one STRING 93061 identifier through UniRef90 co-membership with
# the NCTC 8325 proteome UP000008816. Route B (the shipped KIT-167 demo mapping, offline) is computed beside it on the
# same denominators. Definitions, the judged WP_ form (without version), the cap of 20 accessions per WP_, the
# classes and the decision rule are those of ../step0 (predictions.md there, on branch kit-433-step0); only the
# instrument changed: the client's jobs, waits, paging and refusals instead of the Step 0 script's own requests.
# Usage: Rscript k433-routea.R <lifecycle|full> <out dir>   (from the package root; origin/kit-433-step0 fetched)
# Only aggregates are printed and written (the run's artifact is public): no identifier, no per-feature table.
suppressMessages(library(MultiScholaR))
internal <- function(name) get(name, envir = asNamespace("MultiScholaR"))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1]]
outdir <- args[[2]]
stopifnot(mode %in% c("lifecycle", "full"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

STEP0_COMMIT <- "561988cc2affa251374ab03ba8d98212e071d94a"
STEP0_FOLDER <- "docs/qa/workflow-execution/kit/kit-433/step0"
INPUT_SHA256 <- c(k433_step0_proteomics_ids.tsv = "6499cabd26d690d7ae4040f558cf9da36887b1ceeeb2b8d4237df135386e1dd5",
    k433_step0_transcriptomics_ids.tsv = "595c11574bad4c86c4face2e9fe83e0da8c0351f780a6c29748c814f8b778bea")
CAP_PER_WP <- 20L
T0 <- Sys.time()

client <- internal("uniprotClient")(internal("uniprotClientOptions")(cache_dir = file.path(tempdir(), "uniprot-cache")))
mapIds <- internal("uniprotMapIds")
searchUniprot <- internal("uniprotSearch")

SEC <- list()
phase <- function(name, expr) {
    started <- Sys.time()
    value <- expr
    seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    SEC[[name]] <<- (if (is.null(SEC[[name]])) 0 else SEC[[name]]) + seconds
    rows <- if (is.data.frame(value)) nrow(value) else length(value)
    cat(sprintf(paste("[%4.0f s] %s: %d rows or answers in %.0f s; requests %d, retries %d, job submissions %d,",
        "job errors %d, incomplete jobs %d\n"),
        as.numeric(difftime(Sys.time(), T0, units = "secs")), name, rows, seconds, client$requests, client$retries,
        client$job_submissions, client$job_errors, client$incomplete_jobs))
    value
}
writeItems <- function(x, file) {
    utils::write.table(data.frame(item = names(x), value = vapply(x, function(v) as.character(v)[1], character(1))),
        file.path(outdir, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
callCounts <- function() {
    list(requests = client$requests, retries = client$retries, retry_wait_seconds = round(client$waited_seconds),
        job_submissions = client$job_submissions, job_errors = client$job_errors,
        incomplete_jobs = client$incomplete_jobs, cache_hits = client$cache_hits,
        total_results_mismatches = client$total_mismatches, uniprot_release = client$release,
        wall_seconds = round(as.numeric(difftime(Sys.time(), T0, units = "secs"))))
}
# A refusal of the client ends the run with no coverage table: Route A is every hop or nothing.
refused <- function(e) {
    cat("\nREFUSED:", class(e)[[1]], "\n", conditionMessage(e), "\n")
    writeItems(c(list(outcome = "refused", class = class(e)[[1]], message = conditionMessage(e)), callCounts()),
        "outcome.tsv")
    writeItems(SEC, "seconds-by-phase.tsv")
    str(callCounts())
    quit(status = 1L)
}

# ---- inputs (identifiers only), read at the pinned commit and checked against their SHA-256 ----
readInput <- function(name) {
    file <- tempfile(fileext = ".tsv")
    status <- system2("git", c("show", sprintf("%s:%s/%s", STEP0_COMMIT, STEP0_FOLDER, name)), stdout = file)
    stopifnot(identical(as.integer(status), 0L),
        identical(digest::digest(file, algo = "sha256", file = TRUE), INPUT_SHA256[[name]]))
    utils::read.delim(file, colClasses = "character", na.strings = character(0), quote = "")
}
prot <- readInput("k433_step0_proteomics_ids.tsv")
trx <- readInput("k433_step0_transcriptomics_ids.tsv")
stopifnot(nrow(prot) == 1516L, nrow(trx) == 2822L)
xref <- utils::read.delim("inst/extdata/reference_mapping/references/UP000008816_xref.tsv", quote = "",
    colClasses = "character", na.strings = character(0))
ref_accs <- xref$Entry
xref_sid <- lapply(strsplit(xref$STRING, ";", fixed = TRUE), function(x) x[nzchar(x)])
names(xref_sid) <- xref$Entry
demo <- utils::read.delim(gzfile("inst/extdata/reference_mapping/demo/BPH2900.tsv.gz"), quote = "",
    colClasses = "character", na.strings = "NA")

vid <- function(x) sub("\\.[0-9]+$", "", x)
prot_tok <- strsplit(prot$protein_group, ";", fixed = TRUE)
prot_first <- vapply(prot_tok, function(x) x[[1]], character(1))
trx_wp <- trx$wp_accession
if (mode == "lifecycle") {
    sel <- seq_len(20)
    prot <- prot[sel, , drop = FALSE]; prot_tok <- prot_tok[sel]; prot_first <- prot_first[sel]
    trx <- trx[sel, , drop = FALSE]; trx_wp <- trx_wp[sel]
}
U <- sort(unique(c(unlist(prot_tok), trx_wp[nzchar(trx_wp)])))
cat("mode", mode, "proteomics features", nrow(prot), "transcriptomics genes", nrow(trx), "unique WP_ (universe)",
    length(U), "\n")

# ---- Route A ----
routeA <- function() {
    # The ID mapping jobs that need no search come first: they are the hops that failed at Step 0.
    h1 <- phase("hop1_refseq_to_uniprotkb",
        mapIds(client, vid(U), "RefSeq_Protein", "UniProtKB", db = "uniprotkb", fields = "accession"))
    href <- phase("reference_to_uniref90",
        mapIds(client, ref_accs, "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id"))
    d1 <- h1[order(h1$from, h1$to), , drop = FALSE]
    kb_by_wp <- split(d1$to, d1$from)
    acc_direct <- lapply(kb_by_wp, function(a) utils::head(sort(unique(as.character(a))), CAP_PER_WP))
    h2a <- phase("hop2_accessions_to_uniref90",
        mapIds(client, unlist(acc_direct, use.names = FALSE), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id"))

    # WP_ with no UniProtKB entry: a UniParc text search per WP_ (ID mapping has no RefSeq to UniParc data at 2026_04:
    # 0 rows for 1,619 identifiers in run 49785682801), then the UPIs to UniProtKB in one mapping.
    need_search <- setdiff(vid(U), names(kb_by_wp))
    found <- phase("uniparc_text_search", lapply(need_search, function(wp) {
        unique(searchUniprot(client, "uniparc", sprintf("\"%s\"", wp), "upi")[[1]])
    }))
    names(found) <- need_search
    upi_by_wp <- found[lengths(found) > 0L]
    all_upis <- sort(unique(as.character(unlist(upi_by_wp, use.names = FALSE))))
    hU <- phase("hop1b_upi_to_uniprotkb", mapIds(client, all_upis, "UniParc", "UniProtKB", db = "uniprotkb", fields = "accession"))
    dU <- hU[order(hU$from, hU$to), , drop = FALSE]
    kb_by_upi <- split(dU$to, dU$from)
    upis_nokb <- setdiff(all_upis, names(kb_by_upi))
    srch <- phase("uniref_search_by_upi", lapply(upis_nokb, function(upi) {
        unique(searchUniprot(client, "uniref", sprintf("(uniparc:%s) AND (identity:0.9)", upi), "id")[[1]])
    }))
    names(srch) <- upis_nokb

    # accessions per WP_ (via UniProtKB or via its UPIs), reduced to at most CAP_PER_WP in accession order
    acc_wp <- lapply(vid(U), function(k) {
        a <- if (k %in% names(kb_by_wp)) kb_by_wp[[k]] else unlist(kb_by_upi[upi_by_wp[[k]]], use.names = FALSE)
        sort(unique(as.character(a)))
    })
    names(acc_wp) <- vid(U)
    acc_red <- lapply(acc_wp, utils::head, CAP_PER_WP)
    acc2 <- unique(unlist(acc_red, use.names = FALSE))
    h2b <- phase("hop2_remaining_accessions_to_uniref90",
        mapIds(client, setdiff(acc2, h2a$from), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id"))
    h2 <- unique(rbind(h2a, h2b))
    list(kb_by_wp = kb_by_wp, upi_by_wp = upi_by_wp, need_search = need_search, all_upis = all_upis, upis_nokb = upis_nokb,
        srch = srch, acc_wp = acc_wp, acc_red = acc_red, acc2 = acc2, cl_by_acc = split(h2$to, h2$from),
        href = href, ref_by_cl = split(href$from, href$to))
}
A <- tryCatch(routeA(), uniprot_client_refused = refused)

wp_a <- do.call(rbind, lapply(U, function(w) {
    k <- vid(w)
    cls <- NA_character_; mem <- NA_character_; sid <- NA_character_
    u <- unique(A$upi_by_wp[[k]])
    a <- A$acc_red[[k]]
    sr <- A$srch[intersect(u, A$upis_nokb)]
    if (length(a) == 0L && length(u) == 0L) cls <- "unresolved_no_uniprot"
    cl <- unique(c(unlist(A$cl_by_acc[a], use.names = FALSE), unlist(sr, use.names = FALSE)))
    if (is.na(cls)) {
        m <- unique(unlist(A$ref_by_cl[cl], use.names = FALSE))
        if (length(cl) == 0L) cls <- "unresolved_no_cluster"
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
        ambiguous_string_hop = sum(f$cls == "ambiguous_string"), unresolved = n - res - amb,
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
multi <- which(lengths(prot_tok) > 1L)
conc$protein_groups_multi_token <- length(multi)
conc$protein_groups_multi_all_resolved_same <- sum(vapply(multi, function(i) {
    s <- wp_a[prot_tok[[i]], "sid"]; all(!is.na(s)) && length(unique(s)) == 1L }, logical(1)))

# ---- the written decision rule (unchanged): coverage at least 70 and 55 percent, ambiguity at most 5 percent ----
sa <- summ[summ$route == "A", ]
cover <- stats::setNames(sa$coverage, sa$omic)
same_member_share <- if (conc$wp_both_resolved > 0L) conc$wp_same_member / conc$wp_both_resolved else NA_real_
decision <- list(outcome = "measured", mode = mode,
    route_a_proteomics_coverage = cover[["proteomics"]], route_a_transcriptomics_coverage = cover[["transcriptomics"]],
    route_a_ambiguity_share_max = max(sa$ambiguity_share),
    coverage_rule_met = cover[["proteomics"]] >= 0.70 && cover[["transcriptomics"]] >= 0.55,
    ambiguity_rule_met = all(sa$ambiguity_share <= 0.05),
    same_member_share = round(same_member_share, 4),
    concordance_report_trigger = !is.na(same_member_share) && same_member_share < 0.80)
decision$route_a_rule <- if (mode != "full") "not judged (lifecycle)" else if (decision$coverage_rule_met &&
    decision$ambiguity_rule_met && !decision$concordance_report_trigger) "GO" else "REPORT"

# ---- volume ----
kb_n_all <- lengths(A$acc_wp)
kb_n_all <- kb_n_all[kb_n_all > 0L]
vol <- list(wp_universe = length(U), wp_with_uniprotkb = length(A$kb_by_wp), wp_without_uniprotkb = length(A$need_search),
    wp_with_upi_by_text_search = length(A$upi_by_wp),
    wp_with_neither = sum(lengths(A$acc_wp) == 0L & lengths(A$upi_by_wp[vid(U)]) == 0L),
    wp_with_several_upis = sum(lengths(A$upi_by_wp) > 1L),
    upis = length(A$all_upis), upis_without_uniprotkb = length(A$upis_nokb),
    accessions_total = sum(kb_n_all), accessions_median_per_wp = if (length(kb_n_all)) stats::median(kb_n_all) else NA,
    accessions_max_per_wp = if (length(kb_n_all)) max(kb_n_all) else NA,
    wp_capped = sum(kb_n_all > CAP_PER_WP), accessions_sent_hop2 = length(A$acc2),
    accessions_without_cluster = length(setdiff(A$acc2, names(A$cl_by_acc))),
    wp_accessions_in_more_than_one_cluster = sum(vapply(names(A$acc_red), function(k) {
        length(unique(unlist(A$cl_by_acc[A$acc_red[[k]]], use.names = FALSE))) > 1L }, logical(1))),
    wp_accession_is_reference = sum(vapply(A$acc_wp, function(a) any(a %in% ref_accs), logical(1))),
    reference_accessions = length(ref_accs), reference_with_cluster = length(unique(A$href$from)),
    reference_clusters = length(A$ref_by_cl), clusters_with_several_reference_members = sum(lengths(A$ref_by_cl) > 1L),
    uniref_searches = length(A$upis_nokb))

# ---- lifecycle only: the instrument must see a failure, and a repeat must be answered from the cache ----
if (mode == "lifecycle") {
    probe <- tryCatch({
        mapIds(client, "P12345", "NoSuchDatabase", "UniRef90")
        "no refusal"
    }, uniprot_client_refused = function(e) class(e)[[1]])
    before <- c(client$requests, client$cache_hits)
    again <- mapIds(client, vid(U), "RefSeq_Protein", "UniProtKB", db = "uniprotkb", fields = "accession")
    writeItems(list(failure_probe_class = probe, repeat_new_requests = client$requests - before[[1]],
        repeat_cache_hits = client$cache_hits - before[[2]], repeat_rows = nrow(again)), "lifecycle-probe.tsv")
    cat("lifecycle probe:", probe, "; repeat asked", client$requests - before[[1]], "new requests\n")
}

utils::write.table(cov, file.path(outdir, "coverage-classes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(summ, file.path(outdir, "coverage-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeItems(conc, "concordance.tsv"); writeItems(vol, "volume.tsv")
writeItems(c(decision, callCounts()), "outcome.tsv")
writeItems(SEC, "seconds-by-phase.tsv")
cat("\n== coverage summary ==\n"); print(summ, row.names = FALSE)
cat("\n== decision (written rule) ==\n"); str(decision)
cat("\n== concordance ==\n"); str(conc)
cat("\n== volume ==\n"); str(vol)
cat("\n== calls ==\n"); str(callCounts())

# ---- recorded only, after the result is written: a failure here changes no coverage and is reported as such ----
recorded <- list()
ids_a <- sort(unique(wp_a$sid[wp_a$cls == "resolved"]))
set.seed(433)
smp <- if (length(ids_a) > 100L) sort(sample(ids_a, 100L)) else ids_a
string_ok <- 0L; string_failed <- 0L
for (ch in split(smp, ceiling(seq_along(smp) / 50L))) {
    r <- tryCatch(
        httr2::request("https://string-db.org/api/tsv/get_string_ids") |> httr2::req_user_agent("MultiScholaR") |>
            httr2::req_error(is_error = function(r) FALSE) |> httr2::req_timeout(120) |>
            httr2::req_url_query(identifiers = paste(ch, collapse = "\r"), species = 93061, limit = 5,
                echo_query = 1, caller_identity = "MultiScholaR") |> httr2::req_perform(),
        error = function(e) NULL)
    d <- if (is.null(r) || httr2::resp_status(r) != 200L) NULL else tryCatch(
        utils::read.delim(text = httr2::resp_body_string(r), quote = "", colClasses = "character",
            na.strings = character(0)), error = function(e) NULL)
    if (is.null(d)) { string_failed <- string_failed + 1L; next }
    string_ok <- string_ok + sum(ch %in% d$stringId)
    Sys.sleep(3)
}
recorded$string_sample <- length(smp)
recorded$string_sample_exact_match <- string_ok
recorded$string_requests_failed <- string_failed
writeItems(c(recorded, callCounts()), "recorded-only.tsv")
# What follows decides nothing and has a shorter patience (3 submissions of 5 minutes, a set asked twice at most).
client$options$job_max_submissions <- 3L
client$options$job_wait_seconds <- 300
client$options$incomplete_max_tries <- 2L
locus <- tryCatch(phase("locus_tag_lookup", mapIds(client, trx$locus_tag, "Gene_Name", "UniProtKB", db = "uniprotkb",
    fields = "accession", tax_id = 1280)), uniprot_client_refused = function(e) class(e)[[1]])
recorded$locus_tags_queried <- length(unique(trx$locus_tag))
recorded$locus_tags_with_uniprotkb_hit <- if (is.data.frame(locus)) length(unique(locus$from)) else paste("not measured:", locus)
writeItems(c(recorded, callCounts()), "recorded-only.tsv")
cat("\n== recorded only ==\n"); str(recorded)

# ---- lifecycle only: three Step 0 instrument observations asked again (they were finished jobs with no rows, which
# UniProt's fault also produces); here an answer counts only when it accounts for every identifier ----
if (mode == "lifecycle") {
    again <- function(name, expr) tryCatch(phase(name, expr), uniprot_client_refused = function(e) class(e)[[1]])
    mapped <- function(x) if (is.data.frame(x)) length(unique(x$from)) else paste("not measured:", x)
    versioned <- U[grepl("\\.[0-9]+$", U)]
    to_uniparc <- again("step0_refseq_to_uniparc", mapIds(client, vid(U), "RefSeq_Protein", "UniParc"))
    with_version <- again("step0_versioned_wp", mapIds(client, versioned, "RefSeq_Protein", "UniProtKB",
        db = "uniprotkb", fields = "accession"))
    with_reviewed <- again("step0_reviewed_field", mapIds(client, vid(U), "RefSeq_Protein", "UniProtKB",
        db = "uniprotkb", fields = "accession,reviewed"))
    findings <- list(wp_asked = length(U), wp_mapped_to_uniprotkb_without_version = length(A$kb_by_wp),
        wp_mapped_to_uniparc_by_id_mapping = mapped(to_uniparc), wp_with_version = length(versioned),
        wp_mapped_to_uniprotkb_with_version = mapped(with_version),
        wp_mapped_to_uniprotkb_with_reviewed_field = mapped(with_reviewed))
    writeItems(c(findings, callCounts()), "step0-findings.tsv")
    cat("\n== Step 0 observations asked again ==\n"); str(findings)
}
cat("done in", round(as.numeric(difftime(Sys.time(), T0, units = "secs"))), "s\n")

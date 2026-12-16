# KIT-347 step 0: fetch the public inputs, check them by sha256, build the sample key and the per-ome import tables,
# and stop on any deviation. Aggregate tables go to --out (uploaded); the per-patient derived inputs go to --work only.
#
# Rscript step0.R --work <dir> --out <dir> --inputs inputs.tsv [--fetch true|false]
# Needs: DBI, RSQLite, data.table, digest, jsonlite (no MultiScholaR). Never reads the SQLite table `pvalues`.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
work <- a$work; out <- a$out
dir.create(file.path(work, "raw"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work, "derived"), recursive = TRUE, showWarnings = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
inputs <- k347_read_tsv(a$inputs)
report <- list()
note <- function(check, value, detail = "") report[[length(report) + 1L]] <<- data.frame(check = check, value = as.character(value), detail = detail)

# --- 1. fetch and hash ---------------------------------------------------------------------------------------------
# A download goes to <file>.part, is checked against the server's Content-Length when it states one, and only then renamed;
# a failed or short download leaves nothing behind (F21), so nothing partial is ever hashed, cached or reused.
k347_last_massive <- NA
k347_fetch <- function(url, dest) {
    part <- paste0(dest, ".part"); unlink(part)
    # MassIVE files come over HTTPS (the FTP host times out from the runners); FTP stays as the fallback
    https <- if (grepl("^ftp://massive-ftp\\.ucsd\\.edu/v03/", url))
        paste0("https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f.", sub("^ftp://massive-ftp\\.ucsd\\.edu/v03/", "", url), "&forceDownload=true")
    candidates <- c(https, url)
    last <- NA_integer_; head <- character()
    for (u in candidates) {
        massive <- grepl("massive", u)
        # MassIVE rate-limits (HTTP 429 or a connection that never opens) and stays closed for several minutes once tripped:
        # keep 30 s between its requests and, after a refusal, wait quietly (Retry-After when the server sends it, else 1, 2, 4, 5, 5 min)
        waits <- c(60, 120, 240, 300, 300)
        for (attempt in seq_len(if (massive) length(waits) + 1L else 1L)) {
            if (massive && !is.na(k347_last_massive)) Sys.sleep(max(0, 30 - as.numeric(difftime(Sys.time(), k347_last_massive, units = "secs"))))
            hfile <- paste0(part, ".headers"); unlink(hfile)
            # one request: headers kept with -D; no total time cap (the files are large); a stalled transfer (under 1 kB/s for 5 min)
            # or a connection that cannot open in 60 s ends the attempt
            last <- system2("curl", c("-fsSL", "--connect-timeout", "60", "--retry", "2", "--retry-delay", "30", "--retry-all-errors",
                "--speed-limit", "1000", "--speed-time", "300", "-D", shQuote(hfile), "-o", shQuote(part), shQuote(u)))
            if (massive) k347_last_massive <<- Sys.time()
            head <- if (file.exists(hfile)) readLines(hfile, warn = FALSE) else character()
            # -D collects every response (redirects, retried refusals): only the last one describes the file
            starts <- grep("^HTTP/", head); if (length(starts)) head <- head[utils::tail(starts, 1L):length(head)]
            unlink(hfile)
            want <- suppressWarnings(as.numeric(sub("^[Cc]ontent-[Ll]ength:\\s*([0-9]+).*$", "\\1", grep("^[Cc]ontent-[Ll]ength:", head, value = TRUE))))
            want <- if (length(want)) want[[length(want)]] else NA_real_
            if (last == 0L && file.exists(part) && !(is.finite(want) && file.size(part) != want)) break
            unlink(part); last <- if (last == 0L) -1L else last
            if (massive && attempt <= length(waits)) {
                ra <- suppressWarnings(as.numeric(sub("^[Rr]etry-[Aa]fter:\\s*([0-9]+).*$", "\\1", utils::tail(grep("^[Rr]etry-[Aa]fter:", head, value = TRUE), 1L))))
                wait <- if (length(ra) && is.finite(ra)) min(max(ra, 30), 900) else waits[[attempt]]
                message("KIT-347: ", u, " refused (curl ", last, "); waiting ", wait, " s before attempt ", attempt + 1L)
                Sys.sleep(wait)
            }
        }
        if (file.exists(part)) break
    }
    if (!file.exists(part)) k347_stop("fetch of ", url, " failed (curl ", last, "; tried ", paste(candidates, collapse = " then "), ")")
    file.rename(part, dest)
    lm <- sub("^[Ll]ast-[Mm]odified:\\s*", "", trimws(utils::tail(grep("^[Ll]ast-[Mm]odified:", head, value = TRUE), 1L)))
    list(last_modified = if (length(lm)) lm else NA_character_)
}
versions <- list()
hashes <- do.call(rbind, lapply(seq_len(nrow(inputs)), function(i) {
    f <- file.path(work, "raw", basename(utils::URLdecode(inputs$url[[i]])))
    unlink(paste0(f, ".part"))
    if (!file.exists(f) && !identical(a$fetch, "false")) {
        meta <- k347_fetch(inputs$url[[i]], f)
        versions[[inputs$id[[i]]]] <<- meta$last_modified
    }
    if (!file.exists(f)) k347_stop(inputs$id[[i]], " is not in ", file.path(work, "raw"))
    sha <- k347_sha256(f)
    frozen <- nzchar(inputs$sha256[[i]])
    if (frozen && !identical(sha, inputs$sha256[[i]])) {
        k347_stop(inputs$id[[i]], " has sha256 ", sha, ", the pinned value is ", inputs$sha256[[i]])
    }
    data.frame(id = inputs$id[[i]], file = basename(f), bytes = file.size(f), sha256 = sha, pinned = frozen)
}))
k347_write_tsv(hashes, file.path(out, "input-hashes.tsv"))
# the FASTA's provenance (F20): the server's Last-Modified (kept beside the cached bytes, so a counted run that restores the
# cache still reports the lifecycle download's date) and UniProt's release date file
ver_file <- file.path(work, "raw", "versions.tsv")
if (length(versions)) k347_write_tsv(data.frame(id = names(versions), last_modified = vapply(versions, function(v) if (length(v)) as.character(v[[1L]]) else NA_character_, character(1))), ver_file)
if (file.exists(ver_file)) k347_write_tsv(k347_read_tsv(ver_file), file.path(out, "input-last-modified.tsv"))
reldate <- file.path(work, "raw", "reldate.txt")
if (!file.exists(reldate) && !identical(a$fetch, "false")) try(system2("curl", c("-fsS", "--max-time", "60", "-o", shQuote(reldate), "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt")), silent = TRUE)
if (file.exists(reldate)) file.copy(reldate, file.path(out, "uniprot-reldate.txt"), overwrite = TRUE)
if (identical(a[["fetch-only"]], "true")) { cat("fetched and hashed\n"); quit(status = 0L) }
path <- function(id) file.path(work, "raw", basename(utils::URLdecode(inputs$url[inputs$id == id])))

# --- 2. SQLite: sample key and clinical table ------------------------------------------------------------------------
db <- DBI::dbConnect(RSQLite::SQLite(), path("sqlite"), flags = RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(db), add = TRUE)
rf <- DBI::dbGetQuery(db, "select rawfile_id, rawfile_name, sample_id, run_type, keep, batch, ome_id from rawfiles")
clin <- DBI::dbGetQuery(db, "select sample_id, Sample_label, COVID, Age_less_than_90 as age, Gender, ICU_1 from deidentified_patient_metadata")
for (v in c("COVID", "age", "ICU_1")) clin[[v]] <- suppressWarnings(as.integer(clin[[v]]))
clin$sex <- ifelse(clin$Gender == "M", "male", ifelse(clin$Gender == "F", "female", NA_character_))
clin$icu <- clin$ICU_1
clin$age_band <- k347_age_band(clin$age)
sample_run <- function(ome) {
    r <- rf[rf$ome_id == ome & rf$run_type == "Sample" & rf$keep == 1L, ]
    if (anyDuplicated(r$sample_id)) k347_stop("ome ", ome, ": two kept Sample rawfiles for one sample")
    r
}

# proteomics (N4): the MaxQuant experiment names carry the rawfile name without the leading 202005
pg_file <- path("proteingroups")
pg_head <- strsplit(readLines(pg_file, n = 1L), "\t", fixed = TRUE)[[1L]]
lfq_cols <- grep("^LFQ intensity ", pg_head, value = TRUE)
experiments <- sub("^LFQ intensity ", "", lfq_cols)
r1 <- rf[rf$ome_id == 1L, ]
hit1 <- k347_join_runs(experiments, k347_prot_experiment(r1$rawfile_name), 136L, "proteomics")
note("proteomics: LFQ experiments joined to rawfile_name (prefix rule)", length(experiments), "129 Sample + 7 Control expected")
prot_map <- data.frame(experiment = experiments, sample_id = r1$sample_id[hit1], run_type = r1$run_type[hit1], keep = r1$keep[hit1])
prot_map <- prot_map[prot_map$run_type == "Sample" & prot_map$keep == 1L, ]
note("proteomics: Sample runs with keep = 1", nrow(prot_map))

# lipidomics: LipiDex columns are rawfile_name + ".raw (Fn)"
lip_file <- path("lipidex")
lip <- data.table::fread(lip_file, sep = "\t", check.names = FALSE, data.table = FALSE, na.strings = "")
lip_cols <- names(lip)[9:ncol(lip)]
r2 <- rf[rf$ome_id == 2L, ]
hit2 <- k347_join_runs(k347_lipid_key(lip_cols), r2$rawfile_name, 183L, "lipidomics")
lip_map <- data.frame(column = lip_cols, sample_id = r2$sample_id[hit2], run_type = r2$run_type[hit2], keep = r2$keep[hit2])
lip_map <- lip_map[lip_map$run_type == "Sample" & lip_map$keep == 1L, ]
if (nrow(lip_map) != 129L || anyDuplicated(lip_map$sample_id)) k347_stop("lipidomics: ", nrow(lip_map), " kept Sample columns, 129 one-per-sample expected")
note("lipidomics: Sample columns with keep = 1, one per sample", nrow(lip_map))

# RNA: GEO count columns C<n> / NC<n> to the SQLite Sample_label (the series-matrix title starts with the same label)
geo <- data.table::fread(path("geo_counts"), sep = "\t", check.names = FALSE, data.table = FALSE, quote = "\"")
names(geo)[[1L]] <- "symbol"
if (anyDuplicated(geo$symbol)) k347_stop("RNA: duplicated gene symbols")
geo_cols <- names(geo)[-1L]
geo_label <- k347_geo_label(geo_cols)
if (anyNA(geo_label)) k347_stop("RNA: a count column is not C<n> or NC<n>: ", paste(utils::head(geo_cols[is.na(geo_label)], 3L), collapse = ", "))
rna_sample <- clin$sample_id[match(geo_label, clin$Sample_label)]
if (anyNA(rna_sample)) k347_stop("RNA: ", sum(is.na(rna_sample)), " count columns have no Sample_label")
note("RNA: GEO columns joined to Sample_label", length(geo_cols), "126 expected")
if (length(geo_cols) != 126L) k347_stop("RNA: ", length(geo_cols), " GEO columns joined to Sample_label, 126 expected")
# the join check that is not an outcome (M2): sex, ICU and age of the series-matrix titles against the SQLite
sm <- readLines(gzfile(path("geo_matrix")))
titles <- strsplit(sub("^!Sample_title\t", "", grep("^!Sample_title", sm, value = TRUE)), "\t")[[1L]]
titles <- gsub("\"", "", titles)
tt <- do.call(rbind, lapply(strsplit(titles, "_"), function(x) data.frame(label = paste(x[1:2], collapse = "_"), age = x[[3L]], sex = x[[4L]], icu = x[[5L]])))
ci <- match(tt$label, clin$Sample_label)
if (anyNA(ci)) k347_stop("RNA: a series-matrix title has no Sample_label")
tt$age <- suppressWarnings(as.integer(sub("y$", "", tt$age)))
sex_bad <- sum(tt$sex != clin$sex[ci] & !is.na(clin$sex[ci]))
icu_bad <- sum(grepl("^ICU$", tt$icu) != (clin$icu[ci] == 1L) & !is.na(clin$icu[ci]), na.rm = TRUE)
age_bad <- sum(tt$age != clin$age[ci], na.rm = TRUE)
note("RNA titles vs SQLite: sex mismatches", sex_bad); note("RNA titles vs SQLite: ICU mismatches", icu_bad); note("RNA titles vs SQLite: age mismatches", age_bad)
if (sex_bad + icu_bad > 0L) k347_stop("RNA: series-matrix sex or ICU disagree with the SQLite for ", sex_bad + icu_bad, " samples")

# discovery metabolomics (decided: the authors' processed log2 table, back-transformed 2^x, imported as Other/Custom)
meta_runs <- DBI::dbGetQuery(db, "select r.replicate_id, f.sample_id, f.run_type, f.keep, f.ome_id from metabolomics_runs r join rawfiles f using(rawfile_id)")
meta_runs <- meta_runs[meta_runs$ome_id == 3L & meta_runs$run_type == "Sample" & meta_runs$keep == 1L, ]
if (anyDuplicated(meta_runs$sample_id)) k347_stop("metabolomics: two kept Sample runs for one sample")
bio <- DBI::dbGetQuery(db, "select biomolecule_id, standardized_name from biomolecules where omics_id = 3 and keep = '1'")
if (nrow(bio) != 111L) k347_stop("metabolomics: ", nrow(bio), " kept discovery features, 111 expected")
mm <- DBI::dbGetQuery(db, "select replicate_id, biomolecule_id, raw_abundance from metabolomics_measurements")
mm <- mm[mm$biomolecule_id %in% bio$biomolecule_id & mm$replicate_id %in% meta_runs$replicate_id, ]
ann <- DBI::dbGetQuery(db, "select biomolecule_id, metadata_type, metadata_value from metadata where metadata_type in ('HMDB','KEGG','Class')")
ann <- ann[ann$biomolecule_id %in% bio$biomolecule_id, ]
get_ann <- function(type) { x <- ann[ann$metadata_type == type, ]; as.character(x$metadata_value[match(bio$biomolecule_id, x$biomolecule_id)]) }
bio$hmdb <- get_ann("HMDB"); bio$kegg <- get_ann("KEGG")
valid <- function(x) !is.na(x) & nzchar(x) & !x %in% c("NA", "unknown", "NaN")
note("metabolomics: kept discovery features with HMDB / KEGG id", paste(sum(valid(bio$hmdb)), sum(valid(bio$kegg)), sep = " / "), "43 / 40 expected")
# lipids: the features with a lipid class (S3)
lipclass <- DBI::dbGetQuery(db, "select b.standardized_name, m.metadata_value as class from biomolecules b join metadata m using(biomolecule_id) where b.omics_id = 2 and b.keep = '1' and m.metadata_type = 'Lipid Class'")
lipclass <- lipclass[valid(as.character(lipclass$class)), ]
lip_sel <- lip[lip[["Standardized_name"]] %in% lipclass$standardized_name, ]
if (nrow(lip_sel) != 646L || anyDuplicated(lip_sel[["Standardized_name"]])) k347_stop("lipidomics: ", nrow(lip_sel), " class-annotated features found, 646 expected")
note("lipidomics: class-annotated features found by exact name", nrow(lip_sel))
if (any(lip_sel[, lip_map$column] <= 0, na.rm = TRUE) || anyNA(lip_sel[, lip_map$column])) k347_stop("lipidomics: a zero, negative or missing area in the selected cells")

# --- 3. analysis set -------------------------------------------------------------------------------------------------
have <- Reduce(intersect, list(prot_map$sample_id, lip_map$sample_id, meta_runs$sample_id, rna_sample))
cs <- clin[which(clin$sample_id %in% have & clin$COVID == 1L & clin$icu %in% 0:1 & !is.na(clin$sex) & !is.na(clin$age_band)), ]
cs$patient <- k347_patient_key(cs$sample_id)
counts <- as.data.frame(table(icu = cs$icu, sex = cs$sex))
note("analysis set: COVID patients with all four omes, ICU 0 / 1", paste(sum(cs$icu == 0L), sum(cs$icu == 1L), sep = " / "), "50 / 50 expected")
k347_write_tsv(counts, file.path(out, "analysis-set-counts.tsv"))
k347_write_tsv(as.data.frame(table(icu = cs$icu, age_band = cs$age_band)), file.path(out, "analysis-set-age-bands.tsv"))
if (sum(cs$icu == 0L) != 50L || sum(cs$icu == 1L) != 50L) k347_stop("the analysis set is ", sum(cs$icu == 0L), " non-ICU and ", sum(cs$icu == 1L), " ICU, 50 and 50 expected")
# the batch of the run that carries each patient's data in each ome (lipids: the joined LipiDex column's rawfile)
rf_lip <- r2[hit2, ][r2$run_type[hit2] == "Sample" & r2$keep[hit2] == 1L, ]
cs$batch_prot <- { r <- sample_run(1L); r$batch[match(cs$sample_id, r$sample_id)] }
cs$batch_lipid <- rf_lip$batch[match(cs$sample_id, rf_lip$sample_id)]
cs$batch_metab <- { r <- sample_run(3L); r$batch[match(cs$sample_id, r$sample_id)] }
samples <- cs[, c("patient", "sample_id", "Sample_label", "icu", "sex", "age", "age_band", "batch_prot", "batch_lipid", "batch_metab")]
k347_write_tsv(samples, file.path(work, "derived", "samples.tsv"))

# --- 4. derived import tables (patient key as the run name in every table) ---------------------------------------------
key_of <- function(sample_id) k347_patient_key(sample_id)
# proteomics: keep non-sample columns, rename the analysis set's sample columns, drop the other runs' columns
pg <- data.table::fread(pg_file, sep = "\t", check.names = FALSE, data.table = FALSE, na.strings = "")
sample_cols <- unlist(lapply(experiments, function(e) which(endsWith(names(pg), paste0(" ", e)))))
suffix_of <- function(col) { e <- experiments[vapply(experiments, function(e) endsWith(col, paste0(" ", e)), logical(1))]; if (length(e)) e[[which.max(nchar(e))]] else NA_character_ }
suffixes <- vapply(names(pg), suffix_of, character(1))
keep_cols <- is.na(suffixes) | suffixes %in% prot_map$experiment[prot_map$sample_id %in% cs$sample_id]
pg <- pg[, keep_cols, drop = FALSE]
suffixes <- suffixes[keep_cols]
renamed <- names(pg)
has <- !is.na(suffixes)
renamed[has] <- mapply(function(col, e) paste0(substr(col, 1L, nchar(col) - nchar(e)),
    key_of(prot_map$sample_id[prot_map$experiment == e])), names(pg)[has], suffixes[has], USE.NAMES = FALSE)
names(pg) <- renamed
n_lfq <- sum(grepl("^LFQ intensity p[0-9]{3}$", names(pg)))
if (n_lfq != 100L) k347_stop("proteomics: ", n_lfq, " LFQ columns after the renaming, 100 expected")
note("proteomics: LFQ columns in the derived table", n_lfq)
note("proteomics: protein groups in the file", nrow(pg))
data.table::fwrite(pg, file.path(work, "derived", "prot_pg.txt"), sep = "\t", quote = FALSE, na = "")
# lipids
lcols <- lip_map[match(cs$sample_id, lip_map$sample_id), ]
lipt <- data.frame(Feature.Name = lip_sel[["Standardized_name"]], Lipid.Class = lipclass$class[match(lip_sel[["Standardized_name"]], lipclass$standardized_name)],
    lip_sel[, lcols$column], check.names = FALSE)
names(lipt)[-(1:2)] <- key_of(lcols$sample_id)
data.table::fwrite(lipt, file.path(work, "derived", "lipid.tsv"), sep = "\t", quote = FALSE)
# discovery metabolomics: 2^log2 (back-transform of the authors' processed log2 table)
mr <- meta_runs[match(cs$sample_id, meta_runs$sample_id), ]
metab <- data.frame(Feature.Name = make.unique(bio$standardized_name), HMDB = ifelse(valid(bio$hmdb), bio$hmdb, ""), KEGG = ifelse(valid(bio$kegg), bio$kegg, ""))
for (j in seq_len(nrow(mr))) {
    v <- mm$raw_abundance[mm$replicate_id == mr$replicate_id[[j]]][match(bio$biomolecule_id, mm$biomolecule_id[mm$replicate_id == mr$replicate_id[[j]]])]
    metab[[key_of(mr$sample_id[[j]])]] <- 2^v
}
note("metabolomics: missing cells before import (of 11100)", sum(is.na(as.matrix(metab[, -(1:3)]))))
data.table::fwrite(metab, file.path(work, "derived", "metab.tsv"), sep = "\t", quote = FALSE, na = "")
# RNA: RSEM expected counts rounded half up to integers (decided; the app refuses fractions)
rcols <- match(cs$sample_id, rna_sample)
rna <- data.frame(GeneID = geo$symbol, GeneName = geo$symbol, floor(as.matrix(geo[, -1L][, rcols]) + 0.5), check.names = FALSE)
names(rna)[-(1:2)] <- cs$patient
note("RNA: genes, patients (decided rounding: floor(x + 0.5))", paste(nrow(rna), ncol(rna) - 2L, sep = " x "))
data.table::fwrite(rna, file.path(work, "derived", "rna.tsv"), sep = "\t", quote = FALSE)
# FASTA (UniProt reference proteome, not the authors' 2019 file)
fa <- path("fasta")
if (grepl("\\.gz$", fa)) { system2("gzip", c("-dc", shQuote(fa)), stdout = file.path(work, "derived", "proteome.fasta")) } else file.copy(fa, file.path(work, "derived", "proteome.fasta"), overwrite = TRUE)
nfa <- sum(startsWith(readLines(file.path(work, "derived", "proteome.fasta")), ">"))
note("FASTA: sequences (UP000005640, canonical)", nfa)
# how many protein groups resolve against that FASTA (N3): first accession of each Majority protein IDs
real <- !(pg[["Reverse"]] %in% "+" | pg[["Potential contaminant"]] %in% "+")
acc <- sub("-.*$", "", sub(";.*$", "", pg[["Majority protein IDs"]]))[real]
fh <- grep("^>", readLines(file.path(work, "derived", "proteome.fasta")), value = TRUE)
fa_acc <- sub("^>[a-z]+\\|([^|]+)\\|.*$", "\\1", fh)
ok <- acc %in% fa_acc
note("proteomics: protein groups whose first accession is in the FASTA", sum(ok), sprintf("of %d (%.1f%%)", length(ok), 100 * mean(ok)))
# reported, not a stop (N3): the lifecycle run records the share; accessions retired since 2019 may not resolve
# --- 5. KIT-437 Series C, the "all" sets: every kept Sample run of an ome with a known COVID status, COVID against non-COVID ------
# New code for KIT-437 (the harness's "all" sample set and design); the tables above, written before this section, are not changed.
# Per ome: the kept Sample runs, those with COVID 0 or 1 (the rest are excluded and counted), the group counts, the counts by ICU, sex and
# batch, and the ome's own import table of those runs. Patient keys never leave the work folder; the two count tables are aggregates.
known <- clin$sample_id[clin$COVID %in% 0:1]
add_all <- function(ome, sample_id, batch, features) {
    covid <- clin$COVID[match(sample_id, clin$sample_id)]
    ok <- sample_id %in% known
    if (anyDuplicated(sample_id)) k347_stop("all set, ", ome, ": two runs for one sample")
    ci <- match(sample_id[ok], clin$sample_id)
    k347_write_tsv(data.frame(patient = k347_patient_key(sample_id[ok]), covid = clin$COVID[ci], icu = clin$icu[ci], sex = clin$sex[ci], stringsAsFactors = FALSE),
        file.path(work, "derived", paste0("samples_all-", ome, ".tsv")))
    if (any(!grepl("^p[0-9]{3}$", k347_patient_key(sample_id[ok])))) k347_stop("all set, ", ome, ": a patient key is not three digits")
    cross <- function(variable, value) { t <- as.data.frame(table(level = as.character(value), covid = clin$COVID[ci], useNA = "ifany"), stringsAsFactors = FALSE); if (nrow(t)) cbind(ome = ome, variable = variable, t) }
    list(counts = data.frame(ome = ome, kept_sample_runs = length(sample_id), covid_known = sum(ok), unknown_excluded = sum(!ok),
            covid = sum(covid[ok] == 1L), noncovid = sum(covid[ok] == 0L), features = features,
            valid = sum(covid[ok] == 1L) >= 10L && sum(covid[ok] == 0L) >= 10L),
        cross = rbind(cross("icu", clin$icu[ci]), cross("sex", clin$sex[ci]), cross("batch", batch[ok])))
}
all_out <- list()
# proteomics
pm <- prot_map   # kept Sample runs of the LFQ experiments (before the analysis-set filter)
all_out$proteomics <- add_all("proteomics", pm$sample_id, sample_run(1L)$batch[match(pm$sample_id, sample_run(1L)$sample_id)], nrow(pg))
pm <- pm[pm$sample_id %in% known, , drop = FALSE]
pga <- data.table::fread(pg_file, sep = "\t", check.names = FALSE, data.table = FALSE, na.strings = "")
suffixes_a <- vapply(names(pga), suffix_of, character(1))
pga <- pga[, is.na(suffixes_a) | suffixes_a %in% pm$experiment, drop = FALSE]
suffixes_a <- suffixes_a[is.na(suffixes_a) | suffixes_a %in% pm$experiment]
renamed_a <- names(pga); has_a <- !is.na(suffixes_a)
renamed_a[has_a] <- mapply(function(col, e) paste0(substr(col, 1L, nchar(col) - nchar(e)), key_of(pm$sample_id[pm$experiment == e])), names(pga)[has_a], suffixes_a[has_a], USE.NAMES = FALSE)
names(pga) <- renamed_a
if (sum(grepl("^LFQ intensity p[0-9]{3}$", names(pga))) != nrow(pm)) k347_stop("all set, proteomics: LFQ columns after the renaming differ from the runs")
data.table::fwrite(pga, file.path(work, "derived", "prot_pg_all.txt"), sep = "\t", quote = FALSE, na = "")
rm(pga)
# lipids
lp <- lip_map
all_out$lipidomics <- add_all("lipidomics", lp$sample_id, rf_lip$batch[match(lp$sample_id, rf_lip$sample_id)], nrow(lip_sel))
lp <- lp[lp$sample_id %in% known, , drop = FALSE]
lipt_a <- data.frame(Feature.Name = lip_sel[["Standardized_name"]], Lipid.Class = lipclass$class[match(lip_sel[["Standardized_name"]], lipclass$standardized_name)],
    lip_sel[, lp$column], check.names = FALSE)
names(lipt_a)[-(1:2)] <- key_of(lp$sample_id)
data.table::fwrite(lipt_a, file.path(work, "derived", "lipid_all.tsv"), sep = "\t", quote = FALSE)
# discovery metabolomics
mr_a <- meta_runs[meta_runs$sample_id %in% known, , drop = FALSE]
all_out$metabolomics <- add_all("metabolomics", meta_runs$sample_id, sample_run(3L)$batch[match(meta_runs$sample_id, sample_run(3L)$sample_id)], nrow(bio))
metab_a <- data.frame(Feature.Name = make.unique(bio$standardized_name), HMDB = ifelse(valid(bio$hmdb), bio$hmdb, ""), KEGG = ifelse(valid(bio$kegg), bio$kegg, ""))
for (j in seq_len(nrow(mr_a))) {
    v <- mm$raw_abundance[mm$replicate_id == mr_a$replicate_id[[j]]][match(bio$biomolecule_id, mm$biomolecule_id[mm$replicate_id == mr_a$replicate_id[[j]]])]
    metab_a[[key_of(mr_a$sample_id[[j]])]] <- 2^v
}
data.table::fwrite(metab_a, file.path(work, "derived", "metab_all.tsv"), sep = "\t", quote = FALSE, na = "")
# RNA
all_out$transcriptomics <- add_all("transcriptomics", rna_sample, rep("none", length(rna_sample)), nrow(rna))
rcols_a <- which(rna_sample %in% known)
rna_a <- data.frame(GeneID = geo$symbol, GeneName = geo$symbol, floor(as.matrix(geo[, -1L][, rcols_a]) + 0.5), check.names = FALSE)
names(rna_a)[-(1:2)] <- key_of(rna_sample[rcols_a])
data.table::fwrite(rna_a, file.path(work, "derived", "rna_all.tsv"), sep = "\t", quote = FALSE)
k347_write_tsv(do.call(rbind, lapply(all_out, `[[`, "counts")), file.path(out, "all-set-counts.tsv"))
k347_write_tsv(do.call(rbind, lapply(all_out, `[[`, "cross")), file.path(out, "all-set-cross.tsv"))

# feature counts per view
feat <- data.frame(view = c("proteomics", "lipidomics", "metabolomics", "transcriptomics"), features = c(nrow(pg), nrow(lipt), nrow(metab), nrow(rna)))
k347_write_tsv(feat, file.path(out, "features-per-view.tsv"))
k347_write_tsv(do.call(rbind, report), file.path(out, "step0-checks.tsv"))
dh <- do.call(rbind, lapply(list.files(file.path(work, "derived"), full.names = TRUE), function(f) data.frame(file = basename(f), bytes = file.size(f), sha256 = k347_sha256(f))))
k347_write_tsv(dh, file.path(out, "derived-hashes.tsv"))
cat("step 0 passed\n")

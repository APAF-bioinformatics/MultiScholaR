# KIT-167: rehearsal of the check arms on a runner before the lifecycle (mechanics only; the seed-0 construction is
# never counted; no E8 output is printed). Runner only: Rscript rehearse-arms.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib"), .libPaths()))   # msrval, installed by the harness step before
out <- a[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
kit <- "docs/qa/workflow-execution/kit/kit-167"
for (f in c("construct-v8.R", "score-k167.R", "checks.R", "constructions-lifecycle.R", "arms-k167.R")) source(file.path(kit, f))
K167_ARM_THREADS <- 4L
source(file.path(kit, "ticket.R"))
refdir <- file.path("inst", "extdata", "reference_mapping", "references")
eng <- file.path(out, "blast.tar.gz")
base <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz"
options(timeout = 3600)   # the 296 MB BLAST+ archive took longer than the 60 s default on one runner (mechanics, run 50113965785)
utils::download.file(base, eng, mode = "wb", quiet = TRUE)
utils::download.file(paste0(base, ".md5"), paste0(eng, ".md5"), mode = "wb", quiet = TRUE)
dm <- file.path(out, "diamond-linux64.tar.gz")
utils::download.file("https://github.com/bbuchfink/diamond/releases/download/v2.2.8/diamond-linux64.tar.gz", dm, mode = "wb", quiet = TRUE)
utils::untar(dm, exdir = file.path(out, "diamond"), tar = "internal")
k167EnsureEngine(list.files(file.path(out, "diamond"), "^diamond$", recursive = TRUE, full.names = TRUE)[[1L]])
files_for <- function(u) {
    r <- k167CheckRoles(u)
    lapply(r, function(role) {
        if (role == "engine_blastp") return(eng)
        if (role == "engine_blastp_md5") return(paste0(eng, ".md5"))
        if (role == "strain_HKU419_fasta") return(file.path(refdir, "UP000000750.fasta"))   # stand-in for the PRIDE strain FASTA
        sub_ <- sub("^ref_(UP[0-9]+)_(fasta|xref)$", "\\1.\\2", role)
        file.path(refdir, if (grepl("fasta$", sub_)) sub("\\.fasta$", ".fasta", sub_) else sub("\\.xref$", "_xref.tsv", sub_))
    })
}
# Targeted checks that print fixed tokens only (TRUE/FALSE): the inputs of the blast unit
bl_ok <- tryCatch({
    want <- strsplit(readLines(paste0(eng, ".md5"), warn = FALSE)[[1L]], "\\s+")[[1L]][[1L]]
    identical(unname(tools::md5sum(eng)), want)
}, error = function(e) FALSE)
cat(sprintf("KIT167REH check blast_archive_md5_matches %s\n", bl_ok))
ex <- file.path(out, "blast-ex")
untar_ok <- tryCatch({ utils::untar(eng, exdir = ex, tar = "internal"); TRUE }, error = function(e) FALSE)
bin <- if (untar_ok) list.files(ex, "^blastp$", recursive = TRUE, full.names = TRUE) else character()
cat(sprintf("KIT167REH check blastp_binary_found %s\n", length(bin) == 1L))
if (length(bin) == 1L) {
    Sys.chmod(bin, "0755")
    ver <- tryCatch(suppressWarnings(system2(bin, "-version", stdout = TRUE, stderr = TRUE)), error = function(e) "")
    cat(sprintf("KIT167REH check blastp_version_matches_2.17.0 %s\n", any(grepl("2\\.17\\.0", ver))))
}
dm_bin <- list.files(file.path(out, "diamond"), "^diamond$", recursive = TRUE, full.names = TRUE)
cat(sprintf("KIT167REH check diamond_found %s\n", length(dm_bin) == 1L))
dpath <- getOption("MultiScholaR.diamond_path", "")
cat(sprintf("KIT167REH check diamond_option_is_set %s\n", nzchar(dpath)))
cat(sprintf("KIT167REH check diamond_option_is_executable %s\n", nzchar(dpath) && file.access(dpath, 1L) == 0L))
ver <- tryCatch(suppressWarnings(system2(dpath, "version", stdout = TRUE, stderr = TRUE)), error = function(e) "")
cat(sprintf("KIT167REH check diamond_version_matches_2.2.8 %s\n", any(grepl("2\\.2\\.8", ver))))
ns <- asNamespace("MultiScholaR")
cat(sprintf("KIT167REH check findDiamond_equals_option %s\n", identical(get("findDiamond", ns)(), dpath)))
cd <- tryCatch({ get("checkDiamond", ns)(); "TRUE" }, error = function(e) paste0("FALSE class=", class(e)[[1L]]))
cat(sprintf("KIT167REH check checkDiamond_passes %s\n", cd))
rl <- tryCatch(k167ReferenceList("UP000000750"), error = function(e) NULL)
cat(sprintf("KIT167REH check shipped_reference_list_resolves %s\n", !is.null(rl)))
cat(sprintf("KIT167REH check shipped_fasta_exists %s\n", !is.null(rl) && file.exists(rl$fasta)))
cat(sprintf("KIT167REH check strain_file_exists %s\n", file.exists(file.path(refdir, "UP000000750.fasta"))))
mp <- tryCatch({ k167Map(file.path(refdir, "UP000000750.fasta"), rl, header_classes = "uniprot", threads = 1L); "TRUE" },
               error = function(e) paste0("FALSE class=", class(e)[[1L]], " n_classes=", length(class(e))))
cat(sprintf("KIT167REH check direct_k167Map_runs %s\n", mp))
# V4 hypothesis tokens: the toy annotation through the package parsers, column by column
tdir <- tempfile("toy-"); dir.create(tdir)
ids <- sprintf("M%06d", 1:50)
toy <- k167ToyAnnotation(ids, tdir)
gp <- tryCatch(get("readGff3Cds", asNamespace("MultiScholaR"))(toy$gff)$rows, error = function(e) NULL)
cat(sprintf("KIT167REH check toy_gff_parses %s\n", !is.null(gp)))
if (!is.null(gp)) {
    for (cn in c("type", "protein_id", "locus_tag")) cat(sprintf("KIT167REH check toy_gff_has_%s %s\n", cn, cn %in% names(gp)))
    cat(sprintf("KIT167REH check toy_gff_cds_rows_expected %s\n", sum(gp$type == "CDS") == toy$expected[["gff_cds_rows"]]))
}
gt <- tryCatch(get("readGtfCds", asNamespace("MultiScholaR"))(toy$gtf)$rows, error = function(e) NULL)
cat(sprintf("KIT167REH check toy_gtf_parses %s\n", !is.null(gt)))
# V10 hypothesis tokens: blastp exit status per option variant on a 30-protein query
bdir <- tempfile("blastv-"); dir.create(bdir)
sf <- readLines(file.path(refdir, "UP000000750.fasta"))
hd <- grep("^>", sf)
q <- sf[1:(hd[[31L]] - 1L)]
writeLines(q, file.path(bdir, "q.faa"))
mk <- file.path(dirname(bin), "makeblastdb")
Sys.chmod(c(bin, mk), "0755")
mst <- suppressWarnings(system2(mk, c("-in", file.path(bdir, "q.faa"), "-dbtype", "prot", "-out", file.path(bdir, "db")), stdout = FALSE, stderr = FALSE))
cat(sprintf("KIT167REH check makeblastdb_status %s\n", mst))
variants <- list(base = character(), seg = c("-seg", "yes"), soft = c("-soft_masking", "true"), sw = "-use_sw_tback",
                 evalue = c("-evalue", "1e-5"), maxt = c("-max_target_seqs", "100000"), threads = c("-num_threads", "4"),
                 outfmt = c("-outfmt", paste("6", paste(K167_BLAST_FIELDS, collapse = " "))))
for (nm in names(variants)) {
    st <- suppressWarnings(system2(bin, c("-query", file.path(bdir, "q.faa"), "-db", file.path(bdir, "db"), "-out", file.path(bdir, "o.tsv"),
                                           variants[[nm]]), stdout = FALSE, stderr = FALSE))
    cat(sprintf("KIT167REH check blastp_variant_%s_status %s\n", nm, st))
}
st_all <- suppressWarnings(system2(bin, k167BlastArgs(file.path(bdir, "q.faa"), file.path(bdir, "db"), file.path(bdir, "o.tsv"), threads = 4L),
                                   stdout = FALSE, stderr = FALSE))
cat(sprintf("KIT167REH check blastp_k167BlastArgs_status %s\n", st_all))
res <- list()
for (u in k167CheckUnits()$unit) {
    t0 <- Sys.time()
    k167Step("inputs")
    r <- tryCatch({
        k167Step("inputs")
        da <- k167CheckArm(u, list(files = files_for(u)))
        k167Step("metric")
        m <- k167MetricCheck(data.frame(class = k167CheckTruth(u)$class, call_statistic = da$call_statistic))
        list(da = da, metric = m)
    }, error = function(e) structure(list(cls = class(e)[[1L]], step = K167_STEP$id), class = "k167fail"))
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    if (inherits(r, "k167fail")) {
        line <- sprintf("KIT167REH unit=%s arm=chk seconds=%s status=ERROR class=%s step=%s", u, secs, r$cls, r$step)
    } else {
        line <- sprintf("KIT167REH unit=%s arm=chk seconds=%s status=OK primary=%s", u, secs, r$metric$value)
    }
    cat(line, "\n", sep = "")
    res[[u]] <- data.frame(line = line, stringsAsFactors = FALSE)
}
utils::write.table(do.call(rbind, res), file.path(out, "rehearsal.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

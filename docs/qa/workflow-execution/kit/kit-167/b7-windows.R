# KIT-167 B7 (V7 and the Windows lifecycle leg), run by the installed bundle's R through
# packaging/verify/windows-clean-run.ps1 (reduced environment). It calls no harness function (C35).
#   Rscript b7-windows.R fetch  <workspace> <work dir> <inputs.tsv> <inputs sha256>
#   Rscript b7-windows.R map    <workspace> <work dir> <inputs.tsv> <run> <cpu model> <avx512f>
# fetch: for V6's roles (the four strain FASTAs; the four references' FASTA and cross-reference tables), read the
#   committed file or download it from the manifest's URL (PRIDE paced: requests 12 s apart, 4 attempts at 120, 240
#   and 480 s; ranged rows are never fetched), then verify its SHA-256 and size against the manifest (the manifest's own
#   SHA-256 against the request's). A mismatch stops with no mapping.
# map: the installed package's shipped references are verified against the manifest's reference rows; per strain and
#   threads 1 and 4 the shipped mapping runs and prints the KIT167 lines of checks.R (`KIT167 <stage> <strain>
#   <threads> <field> <value>`). The counted run maps the four real strains (stage "win"). The lifecycle run maps ONLY
#   the blind SF370 seed-0 main construction (K167B-03; never counted; no real strain, so no counted Windows V7 is seen
#   before the counted declaration), regenerated in memory, checked against the pinned hashes of constructions-lifecycle.R
#   when that file exists (else its four hashes are printed as `KIT167 construction SF370s0 0 <role>_sha256 <v>`), written
#   as LF bytes, mapped with k167Map(header_classes = "plain") at threads 1 and 4 and printed under stage "win-lc".
#   The reader (k167V7Read) takes the lines of the step "KIT-167 V7 and the Windows lifecycle leg..." only, with the
#   log's timestamp prefix removed, and only the lines of the stage it is asked for.
# Nothing is written outside <work dir>; the log lines are the output.
args <- commandArgs(trailingOnly = TRUE)
bundle <- args[[1L]]            # windows-clean-run.ps1 passes the bundle directory first
phase <- args[[2L]]
workspace <- args[[3L]]
work <- args[[4L]]
manifest <- args[[5L]]
kit <- file.path(workspace, "docs", "qa", "workflow-execution", "kit", "kit-167")
options(timeout = 3600, HTTPUserAgent = "data-fetch/1.0")  # as the harness's downloads (K167B-10)
sha256 <- function(path) tools::sha256sum(path)[[1L]]
inp <- utils::read.delim(manifest, colClasses = "character", na.strings = character(), quote = "")
strains <- c(B36 = "UP000000625", KPC2 = "UP000000265", BPH2900 = "UP000008816", HKU419 = "UP000000750")
roles <- c(sprintf("strain_%s_fasta", names(strains)), sprintf("ref_%s_fasta", strains), sprintf("ref_%s_xref", strains))
dir.create(work, recursive = TRUE, showWarnings = FALSE)
local_path <- function(role) file.path(work, role)
PACE_GAP <- 12
last_pride <- 0
paced_download <- function(url, dest) {
    pride <- grepl("ftp.pride.ebi.ac.uk", url, fixed = TRUE)
    waits <- if (pride) c(120, 240, 480, 0) else c(30, 30, 0)
    for (w in waits) {
        if (pride) {
            gap <- PACE_GAP - as.numeric(Sys.time() - last_pride, units = "secs")
            if (gap > 0) Sys.sleep(gap)
            last_pride <<- Sys.time()
        }
        ok <- tryCatch({ utils::download.file(url, dest, mode = "wb", quiet = TRUE, method = "libcurl"); TRUE },
                       error = function(e) FALSE, warning = function(w2) FALSE)
        if (ok) return(invisible(TRUE))
        if (w == 0) stop("download failed: ", url)
        Sys.sleep(w)
    }
}
if (identical(phase, "fetch")) {
    want_sha <- args[[6L]]
    if (!identical(sha256(manifest), want_sha)) stop("inputs.tsv differs from the request's hash")
    for (role in roles) {
        row <- inp[inp$role == role, , drop = FALSE]
        if (nrow(row) != 1L) stop("the manifest has no single row for ", role)
        if (nzchar(row$members)) stop("a ranged row is never fetched: ", role)
        dest <- local_path(role)
        if (startsWith(row$url, "repo://")) {
            if (!file.copy(file.path(workspace, sub("^repo://", "", row$url)), dest, overwrite = TRUE)) stop("cannot read ", row$url)
        } else {
            paced_download(row$url, dest)
        }
        if (!identical(format(file.size(dest), scientific = FALSE), row$bytes) || !identical(sha256(dest), row$sha256)) {
            stop(sprintf("input %s differs from the manifest (size %s, sha256 %s)", role, file.size(dest), sha256(dest)))
        }
        cat(sprintf("KIT167FETCH %s %s %s\n", role, file.size(dest), sha256(dest)))
    }
    cat("KIT167FETCH all inputs verified\n")
    quit(status = 0L)
}
stopifnot(identical(phase, "map"))
run <- args[[6L]]
cpu <- args[[7L]]
avx <- args[[8L]]
library(MultiScholaR)
source(file.path(kit, "checks.R"), local = TRUE)
source(file.path(kit, "construct-v8.R"), local = TRUE)
files_of <- getFromNamespace("referenceOrganismFiles", "MultiScholaR")
for (upid in strains) {
    f <- files_of(upid)
    for (pair in list(c("fasta", "ref_%s_fasta"), c("xref", "ref_%s_xref"))) {
        row <- inp[inp$role == sprintf(pair[[2L]], upid), , drop = FALSE]
        if (!identical(sha256(f[[pair[[1L]]]]), row$sha256)) stop("the installed ", pair[[1L]], " of ", upid, " differs from the manifest")
    }
}
cat("KIT167MAP installed references equal the manifest rows\n")
if (identical(run, "lifecycle")) {
    ref <- k167ReadFasta(files_of("UP000000750")$fasta)
    elig <- ref[nchar(ref$sequence) >= 30L, , drop = FALSE]
    con <- k167Construct(ref, seed = k167ConstructionSeed(4L, 0L), kind = "main", groups = k167Groups(elig))
    pinned_file <- file.path(kit, "constructions-lifecycle.R")
    if (file.exists(pinned_file)) {
        source(pinned_file, local = TRUE)
        k167VerifyConstruction(con, K167_CONSTRUCTIONS, "UP000000750", 0L, "main")
        cat("KIT167MAP the construction equals the pinned hashes\n")
    }
    h <- k167ConstructionHashes(con, "UP000000750", 0L, "main")
    cat(sprintf("KIT167 construction SF370s0 0 %s_sha256 %s\n", h$role, h$sha256), sep = "")
    cdir <- file.path(work, "construction")
    k167WriteConstruction(con, cdir, "UP000000750", 0L, "main")
    files <- k167ConstructionFileNames("UP000000750", 0L, "main")
    strain_faa <- file.path(cdir, files[["strain"]])
    reference_faa <- file.path(cdir, files[["reference"]])
    for (th in c(1L, 4L)) {
        res <- k167Map(strain_faa, k167ReferenceList("UP000000750", reference_faa), header_classes = "plain", threads = th)
        cat(k167V7Lines(res$mapping, "win-lc", "SF370s0", th, cpu_model = cpu, avx512f = avx), sep = "\n")
        cat("\n")
    }
    quit(status = 0L)
}
for (s in names(strains)) {
    for (th in c(1L, 4L)) {
        res <- MultiScholaR::mapStrainToReference(local_path(sprintf("strain_%s_fasta", s)), reference = strains[[s]], threads = th)
        cat(k167V7Lines(res$mapping, "win", s, th, cpu_model = cpu, avx512f = avx), sep = "\n")
        cat("\n")
    }
}

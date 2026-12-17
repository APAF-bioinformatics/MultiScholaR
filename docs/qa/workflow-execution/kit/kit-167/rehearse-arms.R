# KIT-167: rehearsal of the check arms on a runner before the lifecycle (mechanics only; the seed-0 construction is
# never counted; no E8 output is printed). Runner only: Rscript rehearse-arms.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
out <- a[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
kit <- "docs/qa/workflow-execution/kit/kit-167"
for (f in c("construct-v8.R", "score-k167.R", "checks.R", "constructions-lifecycle.R", "arms-k167.R")) source(file.path(kit, f))
K167_ARM_THREADS <- 4L
source(file.path(kit, "ticket.R"))
refdir <- file.path("inst", "extdata", "reference_mapping", "references")
eng <- file.path(out, "blast.tar.gz")
base <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz"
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
res <- list()
for (u in k167CheckUnits()$unit) {
    t0 <- Sys.time()
    r <- tryCatch(k167CheckArm(u, list(files = files_for(u))), error = function(e) conditionMessage(e))
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    txt <- if (is.data.frame(r)) r$call_statistic else paste("ERROR", r)
    cat(sprintf("KIT167REH %s %s s | %s\n", u, secs, txt))
    res[[u]] <- data.frame(unit = u, seconds = secs, result = txt, stringsAsFactors = FALSE)
}
utils::write.table(do.call(rbind, res), file.path(out, "rehearsal.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# KIT-295 gate F-S (KIT-297 3.3): is Thermo's ERCC ExFold annotation obtainable, and how many of its ratio-1
# spikes are among SEQC's ERCC rows? The table is fetched by URL, used inside the job only (VAL-47: no licence
# stated; not redistributed) and only its URL, SHA-256, size and subgroup counts are written.
# Usage: Rscript fs-gate.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
url <- "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt"
dest <- file.path(k295Tmp(), "val-private", "exfold.txt")
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
options(k295.expected = NULL)
k295Download(url, dest)
tab <- utils::read.delim(dest, check.names = FALSE, stringsAsFactors = FALSE)
id_col <- grep("ERCC.*ID", names(tab), ignore.case = TRUE, value = TRUE)[[1L]]
grp_col <- grep("subgroup", names(tab), ignore.case = TRUE, value = TRUE)[[1L]]
sub_counts <- as.data.frame(table(subgroup = tab[[grp_col]]), stringsAsFactors = FALSE)
k295Write(sub_counts, file.path(out, "exfold-subgroups.tsv"))
# SEQC's ERCC ids, by the KIT-163 preparation (names only)
data_dir <- k295FetchTicket(163L, roles = c("seqc_tarball", "primepcr"))
env <- msrval::valTicketEnv("docs/qa/workflow-execution/kit/kit-163/prepare.R")
work <- file.path(k295Tmp(), "val-private", "fs")
utils::capture.output(prep <- env$prepareInputs(data_dir, work, datasets = "seqc"))
ids <- sort(unique(unlist(lapply(prep$units, function(u) u$ercc_ids))))
ratio1 <- tab[[id_col]][tab[[grp_col]] %in% c("B", "b")]
res <- data.frame(url = url, sha256 = k295Sha256(dest), bytes = file.size(dest), rows = nrow(tab),
                  id_column = id_col, subgroup_column = grp_col, seqc_ercc_ids = length(ids),
                  exfold_ids_in_seqc = sum(tab[[id_col]] %in% ids), ratio1_subgroup_ids = length(ratio1),
                  ratio1_in_seqc = sum(ratio1 %in% ids), stringsAsFactors = FALSE)
k295Write(res, file.path(out, "fs-gate.tsv"))
print(res, row.names = FALSE); print(sub_counts, row.names = FALSE)

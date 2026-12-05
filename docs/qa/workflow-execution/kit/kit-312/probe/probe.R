# KIT-312 section 6 probe, real run: the 23 ratio-1 ERCC identifiers of the pinned ExFold table against the IMPORT
# state of the six SEQC sites, through the supplied-control entry (protected expression filter, then the RUV design
# `supplied_controls`). Predictions: docs/qa/workflow-execution/kit/kit-312/predictions.md (committed first).
# The public SEQC data is fetched here on the runner the way KIT-295 fetched it: the frozen KIT-295 library
# (k295Download with resume and SHA-256 check, the PRIDE-style transport fallback is not needed here) and the frozen
# KIT-163 preparation are read, unmodified, from the pinned KIT-295 run commit with `git show` (request field
# `fetch_refs` brings the branch); nothing under kit-295 is edited or copied into this tree.
# Only counts are written. Usage: Rscript probe.R <out dir>
FROZEN_COMMIT <- "1e223c96b0a29f632454d5d6ed1febdd68cbc20c"
EXFOLD_URL <- "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt"
EXFOLD_SHA256 <- "5151b394332477301851404d37b907cb6f27c9aaa2569e288531a839d6ca2b3b"

source("docs/qa/workflow-execution/kit/kit-312/probe/probe-lib.R")
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
writeLines(c(probeNow(), commandArgs(trailingOnly = TRUE)), file.path(out, "started.txt"))
tmp <- Sys.getenv("RUNNER_TEMP", tempdir())

# the frozen files, unmodified, from the pinned commit
frozen <- probeReadFrozen(FROZEN_COMMIT, file.path(tmp, "frozen-k295"), file.path(out, "frozen-files.tsv"))

source(file.path(frozen, "kit-295", "k295-lib.R"))      # k295Prelude (installs msrval from this checkout), k295Download, k295FetchTicket
source(file.path(frozen, "kit-295", "plan-writer.R"))   # k295ErccTruth: the ratio-1 subgroup of the ExFold table
k295Prelude()
K295_KIT <- frozen                                      # k295FetchTicket reads <K295_KIT>/kit-163/inputs.tsv
suppressPackageStartupMessages(library(MultiScholaR))

# the SEQC tarball only (the other KIT-163 roles are not needed), then the ExFold table by its pinned hash
data_dir <- k295FetchTicket(163L, roles = "seqc_tarball")
ex <- file.path(tmp, "val-private", "exfold.txt")
dir.create(dirname(ex), recursive = TRUE, showWarnings = FALSE)
options(k295.expected = NULL)
k295Download(EXFOLD_URL, ex)
if (!identical(k295Sha256(ex), EXFOLD_SHA256)) stop("the ExFold table's SHA-256 differs from the pin", call. = FALSE)
truth <- k295ErccTruth(ex, "A-B")[["A-B"]]
listed <- truth$key[truth$class == "null"]
if (length(listed) != 23L) stop(sprintf("the ratio-1 subgroup holds %d identifiers, 23 expected", length(listed)), call. = FALSE)

env <- msrval::valTicketEnv(file.path(frozen, "kit-163", "prepare.R"))
work_prep <- file.path(tmp, "val-private", "prep-163")
utils::capture.output(prep <- env$prepareInputs(data_dir, work_prep, datasets = "seqc"))
units <- prep$units[grepl("^seqc-", names(prep$units))]
sites <- stats::setNames(lapply(units, function(u) list(counts = u$files[["counts"]], design = u$design_path)), sub("^seqc-", "", names(units)))
writeLines(sprintf("sites %d: %s; listed %d", length(sites), paste(names(sites), collapse = ","), length(listed)), file.path(out, "inputs-record.txt"))
if (length(sites) != 6L) stop(sprintf("%d SEQC sites prepared, 6 expected", length(sites)), call. = FALSE)

summary <- probeRun(sites, listed, out, file.path(tmp, "probe-work"))
print(utils::read.delim(file.path(out, "site-results.tsv"), stringsAsFactors = FALSE, quote = "")[, c("site", "status", "failed_stage", "present", "constant",
    "predicted_reach", "base_kept", "kept_by_exemption", "ruv_control_count", "verdict")], row.names = FALSE)
quit(status = probeExitStatus(summary))

# D13: the paper's own truth rule for p15 (kit-160 key state), one row per accession. Usage: Rscript p15-truth.R <out dir>
out <- commandArgs(TRUE)[[1L]]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source(file.path(K317_DIR, "k317-cache-lib.R"))
env <- msrval::valTicketEnv(file.path(K295_KIT, "kit-160", "prepare.R"))
state <- env$loadKeyState(k295FetchTicket(160L))
hits <- lapply(state$acc_keys, unique)
key <- vapply(hits, `[[`, "", 1L); n <- lengths(hits)
at <- match(key, state$species$key)
con <- gzfile(file.path(out, "truth.tsv.gz"), "w")
utils::write.table(data.frame(accession = names(hits), groups = n, status = ifelse(n > 1L, "ambiguous", state$species$truth_status[at]),
    species = ifelse(n > 1L, NA, state$species$species[at])), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)

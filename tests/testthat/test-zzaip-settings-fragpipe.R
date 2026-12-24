test_that("AIP settings fragpipe", {
  base <- function(api) { t <- aipSeed(api); q <- grep("MaxLFQ", names(t)); x <- t[q] * 1.7; names(x) <- sub(" MaxLFQ", "", names(x))
    list(file = aipWrite(api, "fp.tsv", cbind(t, x)), fasta = aipF(api), set = list(fragpipe_use_maxlfq = TRUE, sanitize_names = TRUE, mixed_species_fasta = FALSE)) }
  aipSettings("prot_lfq_fragpipe", base, list("same settings" = list(), "MaxLFQ off" = list(set = list(fragpipe_use_maxlfq = FALSE)), "sample names not cleaned" = list(set = list(sanitize_names = FALSE))))
})

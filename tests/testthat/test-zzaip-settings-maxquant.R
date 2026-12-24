test_that("AIP settings maxquant", {
  file <- function(api, contaminants) { t <- aipSeed(api); q <- grep("^LFQ", names(t)); x <- t[q] * 1.7; names(x) <- sub("^LFQ[.]intensity", "Intensity", names(x)); t <- cbind(t[-(9:10)], x, t[9:10])
    t$Potential.contaminant <- ""; t$Reverse <- ""; if (contaminants) t$Potential.contaminant[2:3] <- "+"; aipWrite(api, "mq.txt", t) }
  base <- function(cont) function(api) list(file = file(api, cont), fasta = aipF(api), set = list(maxquant_use_lfq = TRUE, maxquant_filter_contaminants = TRUE, sanitize_names = TRUE, mixed_species_fasta = FALSE))
  aipSettings("prot_lfq", base(TRUE), list("same settings" = list(), "LFQ off" = list(set = list(maxquant_use_lfq = FALSE)), "contaminants kept" = list(set = list(maxquant_filter_contaminants = FALSE)), "sample names not cleaned" = list(set = list(sanitize_names = FALSE))))
  aipSettings("prot_lfq", base(FALSE), list("contaminant filter off, file has none" = list(set = list(maxquant_filter_contaminants = FALSE))))
})

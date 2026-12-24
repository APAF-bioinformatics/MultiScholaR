test_that("AIP settings psm", {
  base <- function(api) { x <- kit302PlantedPsms(); for (k in c("Master Protein Accessions", "Protein Accessions")) x[[k]] <- gsub("C", "P00003", gsub("B", "P00002", gsub("A", "P00001", x[[k]])))
    list(file = kit302WritePsm(x, file.path(api$inputs$root, "x_PSMs.txt")), fasta = aipF(api), set = list(psm_q_threshold = 0.01, psm_interference = "none", sanitize_names = TRUE, mixed_species_fasta = FALSE)) }
  aipSettings("prot_tmt", base, list("same settings" = list(), "interference 50" = list(set = list(psm_interference = "50")), "confidence 0.6" = list(set = list(psm_q_threshold = 0.6))), psm = TRUE)
})

test_that("AIP settings dia", {
  base <- function(api) list(file = file.path(api$inputs$dir, api$inputs$lane$seed_file), fasta = aipF(api), set = list(dia_route = "DIA", sanitize_names = TRUE, mixed_species_fasta = FALSE))
  aipSettings("prot_dia", base, list("same settings" = list(), "limpa route" = list(set = list(dia_route = "DIA_LIMPA")), "sample names not cleaned" = list(set = list(sanitize_names = FALSE)), "both" = list(set = list(dia_route = "DIA_LIMPA", sanitize_names = FALSE))))
})

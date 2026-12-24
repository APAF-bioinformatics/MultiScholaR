test_that("AIP settings organism", {
  mixed <- function(api) { l <- readLines(aipF(api)); h <- grep("^>", l); k <- h[seq(2, length(h), 2)]; l[k] <- sub("OS=Homo sapiens OX=9606", "OS=Mus musculus OX=10090", l[k]); f <- file.path(api$inputs$root, "mixed.fasta"); writeLines(l, f); f }
  pick <- function(taxon, filter) list(list(selected_organism = as.character(taxon), filter_to_organism = filter), "confirm_organism")
  base <- function(api) list(file = file.path(api$inputs$dir, api$inputs$lane$seed_file), fasta = mixed(api), set = list(maxquant_use_lfq = TRUE, maxquant_filter_contaminants = TRUE, sanitize_names = TRUE, mixed_species_fasta = TRUE), answer = pick(9606, FALSE))
  aipSettings("prot_lfq", base, list("same settings" = list(), "keep only human" = list(answer = pick(9606, TRUE)), "keep only mouse" = list(answer = pick(10090, TRUE)), "mouse, no filter" = list(answer = pick(10090, FALSE)), "Cancel" = list(answer = "cancel_organism"), "Cancel, names not cleaned" = list(set = list(sanitize_names = FALSE), answer = "cancel_organism")))
})

# KIT-357 I04 correction: a STRING values/ranks answer with the header STRING writes (api/tsv/downloadenrichmentresults):
# 14 columns, the last five holding each term's members. Sources: the KIT-347 freeze run (termID, falseDiscoveryRate read
# from the live answer), Bioconductor STRINGdb VALUES_RANKS_STRING_COLUMNS, STRING's API help. The members are invented.
INT_STRING_ANSWER_HEADER <- c("category", "termID", "termDescription", "genesMapped", "genesInSet", "enrichmentScore",
    "direction", "falseDiscoveryRate", "method", "proteinIDs", "proteinLabels", "proteinInputLabels", "proteinInputValues",
    "proteinRanks")

intStringAnswer <- function(category, termID, termDescription, enrichmentScore, falseDiscoveryRate, direction = "top",
    method = "afc", members = 3L) {
    n <- length(termID)
    list_of <- function(prefix) vapply(seq_len(n), function(i) paste(paste0(prefix, i, "_", seq_len(members)), collapse = ","),
        character(1))
    rows <- data.frame(category = category, termID = termID, termDescription = termDescription, genesMapped = seq_len(n),
        genesInSet = 100L + seq_len(n), enrichmentScore = enrichmentScore, direction = direction,
        falseDiscoveryRate = falseDiscoveryRate, method = method, proteinIDs = list_of("9606.ENSP"),
        proteinLabels = list_of("GENE"), proteinInputLabels = list_of("GENE"), proteinInputValues = list_of("0.5_"),
        proteinRanks = list_of("1_"), stringsAsFactors = FALSE)
    paste0(paste(INT_STRING_ANSWER_HEADER, collapse = "\t"), "\n",
        paste(do.call(paste, c(rows, sep = "\t")), collapse = "\n"), "\n")
}

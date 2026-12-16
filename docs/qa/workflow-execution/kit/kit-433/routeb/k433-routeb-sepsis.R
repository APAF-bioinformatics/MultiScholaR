# KIT-433 Route B, acceptance 3: the reference organism route's mapper on the public sepsis identifier tables
# (S. aureus BPH2900; the committed identifier tables of branch kit-433-step0, pinned to its commit 561988cc2), against STRING organism 93061.
# Inputs, named before the run (ticket R3.12 item 3): the KIT-167 demo mapping BPH2900 (shipped in the package, search
# FASTA PXD020791), the protein-group rule of the shipped route (`referenceAccessionForGroups`), the gene rule of the
# transcriptomics writer applied through the deposit's locus-tag to WP_ map (no GFF is read), the shipped cross-reference
# table of UP000008816 (every STRING identifier of an accession counted). No STRING call, no UniProt call, no network.
# Output: aggregates only (summary.tsv); no per-feature table is written.
# Usage: Rscript k433-routeb-sepsis.R <out_dir>   (run from the package root; the branch kit-433-step0 as origin/kit-433-step0)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else "k433-routeb-out"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(MultiScholaR))
internal <- function(name) get(name, envir = asNamespace("MultiScholaR"))

folder <- "docs/qa/workflow-execution/kit/kit-433/step0"
show <- function(name) {
    lines <- system2("git", c("show", sprintf("561988cc2affa251374ab03ba8d98212e071d94a:%s/%s", folder, name)), stdout = TRUE)
    stopifnot(length(lines) > 1L)
    utils::read.delim(text = lines, stringsAsFactors = FALSE, colClasses = "character", quote = "", na.strings = c("", "NA"))
}
prot <- show("k433_step0_proteomics_ids.tsv")
trx <- show("k433_step0_transcriptomics_ids.tsv")
cat(sprintf("proteomics identifiers: %d; transcriptomics genes: %d\n", nrow(prot), nrow(trx)))
stopifnot(nrow(prot) == 1516L, nrow(trx) == 2822L)

demo <- internal("readReferenceMappingDemo")("BPH2900")
cat(sprintf("demo mapping rows: %d (one_to_one %d)\n", nrow(demo), sum(demo$map_status == "one_to_one")))

# The features as the writers would hold them.
groups <- internal("referenceAccessionForGroups")(prot$protein_group, demo)
features_p <- data.frame(feature_id = prot$protein_group, reference_accession_used = groups$reference_accession_used,
    map_status = groups$group_class, reference_upid = "UP000008816", stringsAsFactors = FALSE)
at <- match(trx$wp_accession, demo$strain_accession)
gene_accession <- ifelse(is.na(trx$wp_accession), NA_character_, demo$reference_accession_used[at])
gene_status <- ifelse(is.na(trx$wp_accession), "no_protein", ifelse(is.na(gene_accession), "protein_not_mapped", "one_to_one"))
features_t <- data.frame(feature_id = trx$locus_tag, reference_accession_used = gene_accession, map_status = gene_status,
    reference_upid = "UP000008816", stringsAsFactors = FALSE)

reference <- internal("integrationEnrichmentReferenceOrganism")(features_p, 93061L)
cat(sprintf("reference: %s (%s), STRING species %s, release %s, xref sha256 %s\n", reference$name, reference$upid,
    reference$string_species, reference$release, reference$xref_sha256))
map <- internal("integrationEnrichmentMapReference")

summarise <- function(omic, features) {
    ranked <- data.frame(feature_id = features$feature_id, value = seq_len(nrow(features)) / nrow(features),
        stringsAsFactors = FALSE)
    means <- stats::setNames(rep(0, nrow(features)), features$feature_id)
    mapped <- map(ranked, features, reference, means)
    counts <- mapped$counts
    resolved <- counts$mapped + counts$duplicated
    data.frame(omic = omic, features = counts$features, resolved = resolved, share = round(resolved / counts$features, 4),
        mapped = counts$mapped, duplicated = counts$duplicated, ambiguous = counts$ambiguous, unmapped = counts$unmapped,
        unique_string_ids = length(unique(stats::na.omit(mapped$mapping$identifier))),
        mapping_sha256 = mapped$reference$mapping_sha256, stringsAsFactors = FALSE)
}
result <- rbind(summarise("proteomics", features_p), summarise("transcriptomics", features_t))
# The Step 0 Route B figures (valid, 5970a78fa full run), for the reconciliation: resolved / features.
result$step0_route_b_resolved <- c(1398L, 2234L)
result$step0_route_b_features <- c(1516L, 2822L)
result$step0_decision_rule_share <- c(0.70, 0.55)
result$go_on_the_written_rule <- result$share >= result$step0_decision_rule_share & result$ambiguous / pmax(1L,
    result$resolved + result$ambiguous) <= 0.05
print(result, row.names = FALSE)
utils::write.table(result, file.path(out_dir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")

# The organism of an enrichment run: the species number g:Profiler is asked under (S-13), and, for annotations looked up
# under every organism because the organism box was empty (VAL-1263), the entries of the organism entered.

#' The g:Profiler species a strain or subspecies number belongs to (S-13)
#'
#' From the shipped table `inst/extdata/gprofiler_species_taxa.tsv`: every taxon UniProt's taxonomy lists below each of the
#' thirteen species. A number that is not in it is returned as it is, as is every number while a step recorded before the
#' rule replays (option `MultiScholaR.enrichment_strain_species` = "strain").
#' @param taxonId One normalised taxonomy number, as character.
#' @return The species number, or `taxonId`.
#' @noRd
protEnrichSpeciesTaxon <- function(taxonId) {
    if (identical(getOption("MultiScholaR.enrichment_strain_species"), "strain")) return(taxonId)
    table <- protEnrichStrainTaxa()
    found <- match(taxonId, table$id)
    if (is.na(found)) taxonId else table$species[[found]]
}

#' @noRd
protEnrichStrainTaxa <- function() {
    if (is.null(protEnrichStrainTaxaCache$table)) {
        protEnrichStrainTaxaCache$table <- utils::read.delim(system.file("extdata", "gprofiler_species_taxa.tsv",
            package = "MultiScholaR", mustWork = TRUE), colClasses = "character")
    }
    protEnrichStrainTaxaCache$table
}

protEnrichStrainTaxaCache <- new.env(parent = emptyenv())

# The columns only a lookup under every organism with an empty organism box asks UniProt for (read.delim's spelling of
# "Organism (ID)" and "Taxonomic lineage (Ids)").
UNIPROT_OWN_ORGANISM_COLUMN <- "Organism..ID."
UNIPROT_LINEAGE_COLUMN <- "Taxonomic.lineage..Ids."
UNIPROT_ORGANISM_FIELDS <- "organism_id,lineage_ids"

#' Cut a lookup made under every organism to the organism entered (VAL-1263)
#'
#' An entry is kept when its own taxon is the number entered or has it in its lineage, which is what UniProt's
#' `taxonomy_id:` query of a lookup with that number returns. The FASTA gene names are then filled in again, and the
#' gene names the differential analysis had taken from an entry of another organism are replaced by what such a lookup
#' would have given (the FASTA's name, else none), so that no such protein enters a list, the background or a gene set.
#' A table without the two organism columns (every lookup made with a number, and a mixed species lookup) is returned as
#' it is.
#' @param annotations The project's annotation table.
#' @param daResults The `da_results_for_enrichment` of the run.
#' @param taxonId The number entered, as character.
#' @param idColumn The DA tables' protein identifier column.
#' @param fasta The FASTA table (`aa_seq_tbl_final`), or NULL.
#' @return `list(annotations, da_results)`.
#' @noRd
protEnrichOrganismScope <- function(annotations, daResults, taxonId, idColumn, fasta = NULL) {
    unchanged <- list(annotations = annotations, da_results = daResults)
    if (!all(c(UNIPROT_OWN_ORGANISM_COLUMN, UNIPROT_LINEAGE_COLUMN) %in% names(annotations))) return(unchanged)
    taxonId <- normaliseProtEnrichTaxonId(taxonId)
    organism <- as.character(annotations[[UNIPROT_OWN_ORGANISM_COLUMN]])
    looked_up <- !is.na(organism)
    own <- looked_up & (organism == taxonId |
        grepl(paste0("(^|, )", taxonId, " \\("), as.character(annotations[[UNIPROT_LINEAGE_COLUMN]])))
    kept <- annotations[own, , drop = FALSE]
    attr(kept, "fasta_named_entries") <- intersect(as.character(attr(annotations, "fasta_named_entries")), kept$Entry)
    # An empty table stays empty: the run is then refused as one without annotation.
    if (nrow(kept)) kept <- fillAnnotationGeneNamesFromFasta(kept, as.character(annotations$Entry), fasta)
    foreign <- as.character(annotations$Entry)[looked_up & !own]
    daResults@da_data <- lapply(daResults@da_data, function(table) {
        if (!is.data.frame(table) || !idColumn %in% names(table) || !length(foreign)) return(table)
        accession <- sub("-.*", "", as.character(table[[idColumn]]))
        at <- which(accession %in% foreign)
        names_now <- as.character(kept$gene_names)[match(accession[at], kept$Entry)]
        names_now[!nzchar(names_now)] <- NA_character_
        if ("gene_names" %in% names(table)) table$gene_names[at] <- names_now
        if ("gene_name" %in% names(table)) table$gene_name[at] <- sub("[ :].*", "", names_now)
        table
    })
    list(annotations = kept, da_results = daResults)
}

# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# What counts as a sample column of a wide table: a column of numbers that is not one of the names below (G1-03).
# This is the one place of the rule; the readers and the import page use it.

#' MS-DIAL's columns that are not samples, as patterns on the lower-case name.
#' @noRd
OMICS_MSDIAL_NON_SAMPLE_PATTERNS <- c(
    # ID and name columns
    "peak id", "alignment id", "^name$", "lipid name", "metabolite name",
    # Scan and RT columns
    "^scan$", "rt left", "^rt \\(min\\)$", "rt right", "average rt", "reference rt",
    # Mass columns
    "precursor m/z", "average mz", "reference m/z", "model masses",
    # Intensity metrics (these are per-feature, not per-sample)
    "^height$", "^area$",
    # Adduct and isotope
    "^adduct$", "adduct type", "^isotope$", "^isotope tracking",
    # Identification columns
    "formula", "ontology", "inchikey", "smiles", "^comment$",
    # Annotation tags and matching
    "annotation tag", "rt matched", "m/z matched", "ms/ms matched", "rt similarity", "m/z similarity",
    # Scoring columns
    "simple dot product", "weighted dot product", "reverse dot product", "matched peaks", "total score", "s/n",
    "snratio",
    # Spectral data
    "ms1 isotopes", "msms spectrum", "ms/ms",
    # Legacy patterns
    "post curation", "fill", "reference", "peak shape", "spectral", "^row$", "^class$")

#' LipidSearch's columns that are not samples (exact lower-case names).
#' @noRd
OMICS_LIPIDSEARCH_NON_SAMPLE_COLUMNS <- c("lipidclass", "lipidname", "lipidion", "lipidgroup", "class", "fattyacid",
    "iontype", "adduct", "calcmz", "basert", "mz", "rt", "formula", "grade", "rejection", "prediction", "si", "idx",
    "id", "peakarea", "peakheight", "f-score", "c-score", "meanarea", "meanheight")

#' Annotation columns of XCMS, Progenesis QI and Compound Discoverer exports (exact lower-case names).
#' @noRd
OMICS_VENDOR_NON_SAMPLE_COLUMNS <- c(
    # XCMS
    "feature_id", "featureid", "mz", "mzmed", "mzmin", "mzmax", "rt", "rtmed", "rtmin", "rtmax", "npeaks",
    "ms_level", "peakidx",
    # Progenesis QI
    "compound", "neutral mass (da)", "m/z", "charge", "retention time (min)", "chromatographic peak width",
    "chromatographic peak width (min)", "identifications", "anova (p)", "max fold change", "highest mean",
    "lowest mean", "highest mean condition", "isotope distribution", "maximum abundance", "minimum cv%",
    "accepted compound id", "accepted description", "adducts", "formula", "score", "fragmentation score",
    # Names as R or MZmine write them, and an unnamed row-number column
    "m.z", "retention.time", "retention time", "row m/z", "row retention time", "row id", "similarity", "mean",
    "", "unnamed: 0",
    "mass error (ppm)", "isotope similarity", "retention time error (mins)", "compound link",
    # Compound identifiers written as numbers
    "pubchem", "pubchem id", "pubchem_id", "pubchem cid", "pubchem_cid",
    # Compound Discoverer
    "checked", "tags", "name", "calc. mw", "molecular weight", "rt [min]", "area (max.)", "# chemspider results",
    "reference ion", "delta mass [ppm]", "msi annotation level", "# compounds", "# features")

#' Compound Discoverer's per-comparison and per-group columns (group averages are not samples).
#' @noRd
OMICS_VENDOR_NON_SAMPLE_PATTERN <- "^(annot\\.|group area:|group cv|ratio:|p-value:|adj\\. p-value:|log2 fold change:|mzcloud|mzvault)"

#' Names a first column that runs 1 to n is often given; beside a gene-ID column it is not taken as a sample.
#' @noRd
OMICS_ORDINAL_NAMES <- c("x", "no", "n")

#' Names of a column that numbers the rows, and of a gene-ID column (exact lower-case names).
#' @noRd
OMICS_ROW_NUMBER_NAMES <- c("", "row", "rownum", "row_number", "index", "unnamed: 0")
#' @noRd
OMICS_GENE_ID_NAMES <- c("entrezid", "entrez_id", "entrez", "entrezgene", "entrezgene_id", "entrez gene id",
    "ncbi_gene_id", "geneid", "gene_id")

#' The usual names of an Ensembl gene-ID column (lower case).
#' @noRd
OMICS_ENSEMBL_ID_NAMES <- c("ensembl_gene_id", "ensembl_id", "ensemblid", "ensembl")

#' The usual names of a gene-name column (lower case), in the order they are proposed.
#' @noRd
OMICS_GENE_NAME_SPELLINGS <- c("genename", "gene_name", "symbol", "gene_symbol", "genesymbol", "external_gene_name",
    "hgnc_symbol")

#' Columns of a gene count table that are not samples (exact lower-case names).
#' @noRd
OMICS_COUNT_NON_SAMPLE_COLUMNS <- c("length", "gene_length", "genelength", "effective_length", "effectivelength",
    # Gene identifiers, positions and annotation
    OMICS_GENE_ID_NAMES, OMICS_GENE_NAME_SPELLINGS, "chr", "start", "end", "strand", "biotype", "gene_biotype", "gene_type",
    OMICS_ROW_NUMBER_NAMES)

#' Which columns are never samples, by their names.
#' @param headers Column names as read (a `...<n>` suffix added to a repeated name is ignored).
#' @param layout `msdial` (also every table read by the general reader), `lipidsearch` or `counts`.
#' @return A logical vector the length of `headers`.
#' @noRd
omicsNonSampleColumns <- function(headers, layout = c("msdial", "lipidsearch", "counts")) {
    layout <- match.arg(layout)
    names <- tolower(trimws(sub("\\.\\.\\.[0-9]+$", "", headers)))
    if (layout == "counts") return(names %in% OMICS_COUNT_NON_SAMPLE_COLUMNS)
    known <- names %in% OMICS_VENDOR_NON_SAMPLE_COLUMNS | grepl(OMICS_VENDOR_NON_SAMPLE_PATTERN, names)
    if (layout == "lipidsearch") return(known | names %in% OMICS_LIPIDSEARCH_NON_SAMPLE_COLUMNS)
    pattern <- paste(OMICS_MSDIAL_NON_SAMPLE_PATTERNS, collapse = "|")
    known <- known | grepl(pattern, tolower(headers))
    # An MS-DIAL table saved without the rows above its names still repeats each group's name (average and standard
    # deviation); a sample name is never repeated there.
    if (any(names %in% c("alignment id", "peak id")) && any(names %in% c("average mz", "average rt(min)"))) {
        known <- known | names %in% names[duplicated(names)]
    }
    # XCMS writes its counts per sample group between `npeaks` and `peakidx`.
    from <- match("npeaks", names)
    to <- match("peakidx", names)
    if (!is.na(from) && !is.na(to) && to > from) known[seq(from, to)] <- TRUE
    known
}

#' Whether the first column only numbers the rows: whole numbers from 0 or 1 in order, over at least three rows. Only
#' the first column: that is where a program writes them, and a sample further on could hold any numbers.
#' @return A logical vector the length of the table's columns.
#' @noRd
omicsRowNumberColumns <- function(table) {
    rows <- nrow(table)
    found <- logical(ncol(table))
    if (rows >= 3L && ncol(table)) {
        x <- table[[1L]]
        found[[1L]] <- is.numeric(x) && !anyNA(x) && (all(x == seq_len(rows)) || all(x == seq_len(rows) - 1L))
    }
    found
}

#' A first column called X, No or n that numbers the rows of a table with a gene-ID column further on; `character()`
#' when there is none.
#' @noRd
omicsOrdinalColumn <- function(table) {
    names <- tolower(trimws(names(table)))
    if (length(names) > 1L && names[[1L]] %in% OMICS_ORDINAL_NAMES &&
        any(names[-1L] %in% c(OMICS_GENE_ID_NAMES, OMICS_ENSEMBL_ID_NAMES)) &&
        omicsRowNumberColumns(table)[[1L]]) names(table)[[1L]] else character()
}

#' The columns of a count table that are not samples, among `columns`: by name, or because they number the rows.
#' @noRd
omicsCountNonSample <- function(table, columns) {
    omicsNonSampleColumns(columns, "counts") | columns %in% omicsOrdinalColumn(table)
}

#' The statistic columns of an MS-DIAL alignment table: those marked `Average` or `Stdev` in a line above the names.
#' @param preamble The fields of the lines above the column names.
#' @param n_columns The number of columns.
#' @noRd
omicsStatisticColumns <- function(preamble, n_columns) {
    marked <- logical(n_columns)
    for (fields in preamble) {
        at <- which(tolower(trimws(gsub('"', "", fields))) %in% c("average", "stdev"))
        marked[at[at <= n_columns]] <- TRUE
    }
    marked
}

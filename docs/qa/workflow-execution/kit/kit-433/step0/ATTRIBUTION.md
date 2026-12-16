# Attribution of the two identifier tables in this folder

The two tables, `k433_step0_proteomics_ids.tsv` and `k433_step0_transcriptomics_ids.tsv`, hold identifiers only: no
quantity, no sample name, no run name and no search setting.

- Data set: Mu et al., sepsis multi-omics of Staphylococcus aureus (strain BPH2900 among others).
  - Transcriptomics identifiers: the 2,822 locus tags of the GEO series GSE152835 (count table), joined to their RefSeq
    WP_ accessions through the annotation of RefSeq assembly GCF_900620235.1. NCBI places no restrictions on the use or
    distribution of GEO and RefSeq records.
  - Proteomics identifiers: the 1,516 protein-group accessions (RefSeq WP_, 22 cRAP entries removed) found by the
    project's own search of the raw mass-spectrometry runs of PRIDE project PXD016504 (SWATH/DIA) against a RefSeq
    FASTA. PXD016504 and PXD020791 (the DDA project whose search FASTA the KIT-167 demo used) are released under
    Creative Commons Public Domain (CC0), as read from the PRIDE API on 2026-12-16.
- Paper: Mu A, et al. 2023, Nature Communications 14:1530, doi:10.1038/s41467-023-37200-w. The second reference PRIDE
  lists for PXD016504: mSystems 2026, doi:10.1128/msystems.01183-25.
- Tool: DIA-NN 2.7.0 (the program's licence governs the program, not its output). The tables were derived by the project:
  identifiers only.
- Use here: the KIT-433 Step 0 measurement of how many of these identifiers two routes resolve to a STRING identifier of
  organism 93061. The coordinator accepted this input route (identifier-only tables committed with the script).

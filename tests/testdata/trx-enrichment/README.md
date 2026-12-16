# Recorded UniProt answers for the gene-level enrichment route (KIT-432 Part 2, test 11)

Recorded on 2026-12-17 from `https://rest.uniprot.org/uniprotkb/search` (UniProt release 2026_04, 04-November-2026;
UniProt data are CC BY 4.0), `format=tsv`, `fields=accession,reviewed,organism_id,gene_primary,gene_synonym,gene_oln,gene_orf,go_id,xref_ensembl_full,xref_geneid`.
The parser reads the columns by position, so the answer's own header labels are kept as UniProt sent them. No project data
was sent; the queries name public genes only.

| file | query | page size |
|---|---|---|
| uniprot-yeast_p1.tsv, uniprot-yeast_p2.tsv | `(gene_exact:HHF1 OR gene_exact:HHF2 OR gene_exact:TFC3) AND organism_id:559292` | 1 (two pages; page 1's `Link: rel="next"` header is in uniprot-yeast_p1.link) |
| uniprot-ens.tsv | `xref:ensembl-ENSG00000141510 AND organism_id:9606` | 3 (first page of 18) |
| uniprot-geneid.tsv | `xref:geneid-7157 AND organism_id:9606` | 3 (first page of 7) |
| uniprot-dnaa.tsv | `gene_exact:dnaA AND taxonomy_id:1280` | 6 (first page of 16; six strains) |

SHA-256 of the files:

```
802d5ceb563d5472111e40c233c965ba8a0f8aaece117df8197bf0d76d8b732a  uniprot-dnaa.tsv
f88b7c4d82c3f364c90a79145902b2d224932130a9d98e7814eb218c22fa72d9  uniprot-ens.tsv
00757ae609cd42d43198c2087d55154d0b5c04a14e36e2247688bfc6964f9bb1  uniprot-geneid.tsv
fe60878dc8393fc25bbccdb5727446961061975ebf1f1b1fba181aa6076997c2  uniprot-yeast_p1.link
9f56b9df9d41f48aff3c43c3d0e80d8508850a6ee75a576d2410551b695f5982  uniprot-yeast_p1.tsv
127673211511d66a113801b3f388dd00f57d36c370c4466c41d34a3b2419b56c  uniprot-yeast_p2.tsv
```

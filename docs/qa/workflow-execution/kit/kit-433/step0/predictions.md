# KIT-433 Step 0: decisions and predictions, written and committed before any run (2026-12-16 AEDT)

Script: `k433-step0.R` in this folder (measurement script, no package code). Inputs: the two identifier-only tables in
this folder (feature identifiers of the public sepsis S. aureus BPH2900 data: GEO GSE152835 locus tags, the deposit's
locus-tag-to-RefSeq map, PRIDE PXD016504 DIA-NN protein-group accessions; no quantity, no sample name). The BPH2900 search
FASTA of the package's demo mapping is PXD020791 (a different PRIDE project of the same strain; the raw runs are PXD016504).
SHA-256: proteomics ids 6499cabd26d690d7ae4040f558cf9da36887b1ceeeb2b8d4237df135386e1dd5, transcriptomics ids
595c11574bad4c86c4face2e9fe83e0da8c0351f780a6c29748c814f8b778bea.

## Decisions (fixed before measurement)
- Judged WP_ variant: the feature identifier unchanged (with version). Rule: a lifecycle check on 20 identifiers sends both
  forms; only if the unchanged form maps 0 of 20 and the stripped form maps more is the stripped form judged. The other form
  is recorded only (hop 1 to UniProtKB, no further hops).
- Protein groups: the first token, as today's parser takes it. All tokens are resolved and the agreement of the one
  two-member group is recorded.
- Coverage = features resolved to exactly one STRING id / all features. Ambiguity share = features with several STRING ids
  (several reference members in the UniRef90 clusters, or several STRING ids for the member) / (one + several).
  Denominators: 1,516 WP_ features, 2,822 genes (206 genes without a WP_ count as unresolved; ceiling 2,616 = 92.7 percent).
- Per-WP_ accessions are reduced to at most 20 (reviewed first, then accession order) before the UniRef90 hop (identical
  sequences share a UniRef90 cluster; the number capped and the share of WP_ whose accessions fall in more than one cluster
  are reported).
- Any failed UniProt request (three tries) is `request_failed`, never `unresolved`, makes the run exit non-zero and is an
  instrument defect under VAL-54. The STRING sample check (keyless get_string_ids, limit 5, 100 ids) is a check only: a
  failure there is counted and reported, not a coverage defect.
- Decision rule per route (unchanged from the ticket): GO if proteomics >= 70 percent AND transcriptomics >= 55 percent
  AND ambiguity <= 5 percent; otherwise REPORT. Concordance REPORT trigger: among WP_ resolved by both routes, the share
  with the same reference member below 80 percent is a REPORT for Route A regardless of its coverage.
- Warning floor for the later implementation (fixed now, the result does not move it): warn when fewer than 50 percent of an
  omic's features are resolved to exactly one STRING id (ambiguous features count as not resolved).

## Predictions
- Route A: proteomics 75 to 85 percent, transcriptomics 60 to 70 percent, ambiguity below 3 percent. A miss of more than 15
  points is reported with an explanation.
- Route B (the same join the auditor ran locally): proteomics 92.3 percent (1,399 of 1,516) and transcriptomics 79.2 percent
  (2,234 of 2,822), ambiguity at most 2 percent.
- Concordance (WP_ resolved by both routes): same reference member 85 to 97 percent; same STRING id at least as high. Gene and
  its protein reach the same STRING id in 99 percent or more (by construction through the WP_). The direct locus-tag lookup
  (Gene_Name, taxon 1280) resolves under 5 percent of locus tags.
- Volume: WP_ universe about 2,604; UniProtKB accessions per WP_ unknown (the lifecycle measures it); accessions sent to
  UniRef90 at most 52,080 (cap 20 x 2,604).
- Request arithmetic (full run): UniProt jobs = 11 (UniProtKB, judged) + 11 (UniProtKB, other form) + 3 (UniParc) + 3
  (locus tags) + at most 6 (UniRef90, chunks of 10,000) + 1 (reference) = at most 35; polls about 3 to 10 per job (cap 200
  per job), so about 100 to 350; result downloads 1 per job (stream, no paging); UniRef search requests = the number of
  WP_ with no UniProtKB entry but a UniParc entry (predicted 50 to 300; upper bound 2,604); STRING 2 requests. Total
  about 400 to 900 requests.
- Time: lifecycle script 5 to 10 minutes (ceiling 15); full script 30 minutes (range 15 to 45), runtime ceiling 60 minutes
  (twice the prediction); each run adds about 10 minutes of library set-up. Runner-hours: lifecycle about 0.3, full about
  0.7; ceiling for the item 4 runner-hours including at most three instrument reruns (VAL-54).

## Amendment after lifecycle runs 1 to 3 (2026-12-16 22:10 AEDT; coverage predictions and thresholds unchanged)
Lifecycle runs (instrument only, no counted result): run 1 failed on backend job errors; run 2 showed that the `reviewed`
field returns an empty table and that the RefSeq_Protein to UniParc mapping returns no rows; run 3 completed (0 failed
requests). Instrument changes, none touching a threshold or definition: UniProtKB hop asks for the accession only, the
reduction to 20 accessions per WP_ is by accession order (not reviewed first); backend job errors are resubmitted
(at most 3 submissions); WP_ without a UniProtKB entry go to UniParc by ID mapping (default columns), then by a UniParc
text search per WP_, then UPI to UniProtKB by ID mapping, then the shared accession route; UPIs with no UniProtKB
entry go to the UniRef search. Request arithmetic restated: jobs at most 35 + 3 (UniParc) + 3 (UPI to UniProtKB) = 41;
UniParc text searches = WP_ with no UniProtKB entry and no mapped UPI (upper bound 2,604, predicted 600 to 1,300 since
the stripped form of 38 test identifiers reached UniProtKB for 18); UniRef searches under 100. Time prediction: full
script 45 minutes (range 25 to 80), runtime ceiling 90 minutes (twice).

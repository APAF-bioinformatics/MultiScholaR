# KIT-433 Route A, measured with the package's UniProt client: bindings and predictions, committed before any run (2026-12-17 AEDT)

Script: `k433-routea.R` in this folder. It calls the client in `R/utils_uniprot_client.R` of the commit under test.
Inputs: the two identifier-only tables of `../step0` at commit 561988cc2affa251374ab03ba8d98212e071d94a (branch
`kit-433-step0`), read with `git show` and checked in the script against their SHA-256
(proteomics ids 6499cabd26d690d7ae4040f558cf9da36887b1ceeeb2b8d4237df135386e1dd5, transcriptomics ids
595c11574bad4c86c4face2e9fe83e0da8c0351f780a6c29748c814f8b778bea) and row counts (1,516 and 2,822); the reference
cross-reference table and the demo mapping shipped in `inst/extdata/reference_mapping/`.

## What is unchanged from Step 0
Definitions, denominators, the judged WP_ form (without version), the first token of a protein group, the cap of 20
accessions per WP_ in accession order, the classes, the decision rule per route (coverage at least 70 percent for
proteomics and 55 percent for transcriptomics, ambiguity at most 5 percent; same reference member below 80 percent among
WP_ resolved by both routes is a report) and the coverage predictions: all as written in `../step0/predictions.md`.
Route B is computed offline from the shipped demo mapping on the same denominators, as at Step 0.

## What changed: the instrument only
- Every UniProt request goes through the package client: ID mapping jobs in chunks of 5,000 identifiers, a failed job
  submitted again after a wait (at most 8 submissions, each waited for at most 10 minutes), results read page by page
  (500 rows, next page from the Link header) instead of the stream address, every search read to its last page (Step 0
  read one page of 25 or 50 rows), HTTP 429/500/502/503/504 and connection failures tried again (at most 5 attempts,
  Retry-After obeyed), one UniProt release per run, answers kept per request and release for the length of the run.
- A refusal of the client ends the run with outcome `refused` and no coverage table. Step 0 counted failed requests in a
  class of their own and carried on; here Route A is every hop or nothing.
- Order: the ID mapping jobs that need no search run first (they are the hops that failed at Step 0), then the searches.
- Not asked again, with the Step 0 evidence kept: the RefSeq_Protein to UniParc mapping (no rows for any identifier at
  release 2026_04) and the look-up of the other WP_ form (recorded only at Step 0).
- Recorded only, after the result files are written and unable to change them: the STRING sample check (100 identifiers,
  keyless) and the direct locus-tag look-up (Gene_Name, taxon 1280; 3 submissions of 5 minutes at most).

## Predictions
- Coverage (unchanged): Route A proteomics 75 to 85 percent, transcriptomics 60 to 70 percent, ambiguity below 3 percent.
  Route B as measured at Step 0: 1,398 of 1,516 and 2,234 of 2,822.
- Requests (full run): ID mapping jobs 1 (WP_ to UniProtKB, about 2,600 identifiers) + 1 (reference proteome to UniRef90,
  about 2,900) + 2 (accessions to UniRef90, about 5,400) + 1 (UPIs to UniProtKB) + 1 (remaining accessions) + 1 (locus
  tags) = 7, more only by resubmission; status polls 2 to 40 per submission; result pages about 32; searches about 3,200
  (one UniParc text search per WP_ without a UniProtKB entry, one UniRef search per UPI without one: UniProt offers no
  batch form that says which identifier a row answers). Total 3,300 to 3,500 requests, sequential, half a second apart.
- Time: lifecycle (20 features per omic) 5 to 20 minutes, limit 40; full script 50 minutes (range 40 to 75 when UniProt's
  mapping service is failing as it did on 16 December), limit 100 minutes (twice the prediction). Each job adds about 10
  minutes of library set-up.
- Lifecycle acceptance (instrument, no counted result): the script ends with exit 0 and outcome `measured`; a mapping with
  an unknown source database is refused as `uniprot_request_invalid`; the repeated first mapping sends no new request.
- If UniProt's mapping service stays unavailable for the whole of the client's patience, the outcome is `refused` with the
  class and the counts of submissions and job errors; that is a result of the instrument, reported as it is.

## Amendment after the first full run (2026-12-17 AEDT; coverage predictions, definitions and thresholds unchanged)
Run 49878403302 ended with exit 0 but is not a Route A measurement: two mapping jobs ended FINISHED with no pair and no
identifier reported as not mapped (WP_ to UniProtKB: no pair for 2,607 identifiers, where the same request at the same
release gave pairs for 988 at Step 0; accessions to UniRef90: no cluster for 5,600 UniProtKB accessions, each of which
belongs to a cluster by construction). That is the silent form of UniProt's fault: the service keeps a job as finished
when its back end answers without rows. Instrument change, in the client: a finished job must name every identifier, as
mapped or as not mapped (`failedIds`); a job that does not is not used, the same identifiers are asked again in another
order (the stored answer of a finished job is returned for the same request), at most 5 times, and then the client
refuses (`uniprot_result_incomplete`). The script only adds the count of such jobs to its tables. Request arithmetic
restated: one more request per job (the list of identifiers not mapped), one more paged read for jobs read as entries,
and the jobs asked again. Time prediction unchanged when UniProt is healthy; each job asked again adds 1 to 5 minutes.

## Amendment for the further attempt (2026-12-17 09:20 AEDT; coverage predictions, definitions, thresholds and the measured chain unchanged)
Lifecycle run 49901255602 was refused by the client's own accounting rule on a whole answer (instrument failure, no
result): UniProt answers an identifier whose target belongs to another data set in a third list, `suggestedIds` (for
RefSeq_Protein to UniProtKB: a protein that is in UniParc only), and the rule did not count it. Instrument change: the
`from` of each `suggestedIds` entry counts as accounted for. The suggested targets are not used: the chain still finds
the UniParc entry of such a protein with its own text search.
Added to the lifecycle only, after the result files, recorded only: three Step 0 instrument observations are asked
again for the 38 lifecycle identifiers, each judged only on an answer that accounts for every identifier: RefSeq_Protein
to UniParc by ID mapping maps nothing; the WP_ form with its version maps nothing to UniProtKB; adding the `reviewed`
field to the UniProtKB results leaves no row. Prediction, from a probe with generic public identifiers (two Bacillus
subtilis RefSeq proteins that are in UniParc only, one human RefSeq protein, one made-up identifier): the first holds
(RefSeq_Protein to UniParc gives no pair on a whole answer: every real identifier comes back as a suggestion without a
target); the second does not (identifiers with their version map as those without); the third was not probed.
Lifecycle acceptance as before (exit 0, outcome `measured`, the unknown-database probe refused, the repeated mapping
sends no request), with `incomplete_jobs` reported. Time: lifecycle 6 to 15 minutes (limit 20); full script 50 to 70
minutes, limit set from what the ceiling leaves at dispatch.

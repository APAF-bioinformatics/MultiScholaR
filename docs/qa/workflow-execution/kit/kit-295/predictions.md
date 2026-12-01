# KIT-295 shared stage: predictions, written before each request (VAL-54). Amended in their own commit before a re-send.

## Request A (parse check, S0, F-R) at package commit 8f051cac

- parse-check: all 7 prepare.R, 7 test-prepare.R and the 5 R files of this folder parse (exit 0). A parse error is a mechanics defect: fix, amend this file, re-send (at most 3 per item).
- S0: every https URL of the seven inputs.tsv answers with HTTP 200 after redirects (HEAD, or a one-byte range GET where HEAD is refused) and the served size equals the declared bytes wherever the server reports a length. The Bioconductor current URLs answer 200; the archive URLs of airway 1.32.0 and seqc 1.46.0 answer 200 or 404 (an unpredicted 404 on the current URL is a stop). Rows with a members file keep the zip size.
- F-R: PRIDE answers `Accept-Ranges: bytes`, the ranged end-of-central-directory read returns 206, the zip is not ZIP64, and all four IonStar members verify by SHA-256 (gate F-R passed). If it does not, the fallback is the per-job resumed full download in a job with enough disk and the owner is told.
- Spend: one job, about 6 minutes (set-up 4 to 5, scripts 1 to 2), about 0.4 core-hours.

## Requests P1 to P3 (step P: the seven preparation jobs, `prep-run.R`), written before the requests

Request A's outcome: parse check passed, gate F-R passed, S0 had one unpredicted row (KIT-163 counts at NGDC: curl exit 35 on the HEAD; the harness download retries with resume). Spend of A: 13.5 job minutes, 0.90 core-hours (set-up 11.5 minutes; every later estimate uses 12 minutes of set-up per job).

Requests: P1 = KIT-160 alone; P2 = KIT-162 then KIT-163; P3 = KIT-161, KIT-165, KIT-166, KIT-168. All fetch by accession with resume and the MANIFEST SHA-256 check; nothing goes to the laptop.

Predictions (the preparations and their tests were written without running R, so the first run of each is also its first test):
- Fetch: every role verifies (size then SHA-256); the NGDC `counts` file needs at least one resumed attempt. KIT-161: Cox zip whole (38 MB), IonStar by range (4 members, as F-R).
- Ticket tests: the bulk pass; I expect one or more test failures or errors per preparation from blind writing (a mechanics defect: fixed, committed alone with this file amended, re-sent; at most three per item). A test that skips for a missing package is recorded as skipped.
- `prepareInputs`: completes for 160 (p15), 161, 162, 163, 165, 166, 168. An unpredicted refusal that names a data fact (a column, a count) is a stop for that item, not a fix: for example KIT-162 gate F0 (the Proteome Discoverer protein export exists), KIT-165 G-L2's expected counts, KIT-166 G-M1.
- Counts recorded: PXD055981 protein groups at most 8,335; Cox 6,694; IonStar `ion1` and TMT protein groups under 10,000; ST002402 block rows positive 342 and negative 212; Quartet RNA rows five-digit; ERCC row counts recorded for Quartet, SEQC and Schurch (no prediction of their value: it decides the supplied-control rows).
- Time and spend: P1 about 40 minutes of scripts (1.2 GB report, parquet read) plus 12 set-up = 52 minutes, 3.5 core-hours; P2 about 30 plus 12 = 42, 2.8; P3 about 25 plus 12 = 37, 2.5. Total about 8.8 core-hours, attribution "step P, preparations and their tests, for KIT-1NN".

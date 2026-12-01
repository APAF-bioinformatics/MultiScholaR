# KIT-295 shared stage: predictions, written before each request (VAL-54). Amended in their own commit before a re-send.

## Request A (parse check, S0, F-R) at package commit 8f051cac

- parse-check: all 7 prepare.R, 7 test-prepare.R and the 5 R files of this folder parse (exit 0). A parse error is a mechanics defect: fix, amend this file, re-send (at most 3 per item).
- S0: every https URL of the seven inputs.tsv answers with HTTP 200 after redirects (HEAD, or a one-byte range GET where HEAD is refused) and the served size equals the declared bytes wherever the server reports a length. The Bioconductor current URLs answer 200; the archive URLs of airway 1.32.0 and seqc 1.46.0 answer 200 or 404 (an unpredicted 404 on the current URL is a stop). Rows with a members file keep the zip size.
- F-R: PRIDE answers `Accept-Ranges: bytes`, the ranged end-of-central-directory read returns 206, the zip is not ZIP64, and all four IonStar members verify by SHA-256 (gate F-R passed). If it does not, the fallback is the per-job resumed full download in a job with enough disk and the owner is told.
- Spend: one job, about 6 minutes (set-up 4 to 5, scripts 1 to 2), about 0.4 core-hours.

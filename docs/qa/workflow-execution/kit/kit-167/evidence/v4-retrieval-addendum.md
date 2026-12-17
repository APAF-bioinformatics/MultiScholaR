# KIT-167 V4 retrieval attempt: declaration addendum (owner decision VAL-1136, option b)

One new, separately declared fetch attempt, authorised beyond the VAL-54 budget; not a budget reset. If it fails, V4 stays at option (a) (the original items, `expected-v4.tsv` sha256 f9d778eb...).

## Step 1 done: the listing (run 50110447532, commit 25c1aee9; run 50107205706 was an instrument defect with no API call)

One PRIDE Archive API call per accession (8 calls, 20 s apart, from a runner), HTTP 200 each, no Retry-After header. Findings:
- The listing offers two protocols only: FTP (`ftp.pride.ebi.ac.uk`, the host that refused us; its https form is the one the derive scripts used) and Aspera (`prd_ascp@fasp.ebi.ac.uk`). Globus is not offered for these accessions. There is no second HTTPS data host.
- The `fileName==` filter was not applied by the API: each call returned the first five files of the accession, not the target file. So no target size or checksum was obtained; the sizes come from the first successful HEAD/range read of each file (recorded below), not from the listing.
- Aspera needs `ascp` (IBM Aspera CLI), which the runner image does not have: a new install. NOT used unless the owner or coordinator approves it.

## Route, spacing, ceiling (to be ratified before dispatch)

- Route: https `ftp.pride.ebi.ac.uk`, the only data host that needs no new dependency. One connection at a time, strictly serial; nothing in parallel.
- Files (8, each fetched once): `ResultsB36.xlsx`, `ResultsKPC2.xlsx`, `ResultsBPH2900.xlsx`, `ResultsHKU419.xlsx` (DIA, small), and the four `*_MQtxt.zip` members `txt/proteinGroups.txt` (byte-range reads of the zip tail and the member, as in `derive-v4b.sh`; the zips are not downloaded whole).
- Spacing: 5 minutes between requests; a refusal backs off 10, 20, 40, 80 minutes (honouring any Retry-After if longer); a file that is refused 4 times is recorded as not retrieved and the next file is tried after the back-off.
- Ceiling: 180 minutes wall clock for the fetch job (about 3.0 runner-hours; the job is almost all waiting). It stops at the ceiling, whatever remains.
- Each file once: sha256 and size recorded at first success; the retrieved files are written as a runner-side copy (an Actions cache keyed by the sha256 list, plus a private artifact), so V4 derivation and every later job read the copy and never contact PRIDE. Only aggregates leave the runner (VAL-1114).
- Outcomes recorded in `runs.tsv` and 27.14: per file retrieved / refused count / sha256 / size. If any of the 8 is missing at the ceiling, V4 falls back to option (a) and the reason is reported.

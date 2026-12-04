# KIT-295 amendment: fetch transport fallback (fetchfix)

Date 2026-12-04. Owner approved: a transport fallback, nothing else.

## Diagnosis

The counted R2 LFQ cells (cox-full, ion1-full) failed three times with "range request failed". HTTPS (port 443) on
ftp.pride.ebi.ac.uk refuses connections; HTTP (port 80) and FTP on the same host serve byte ranges. The harness read
the PRIDE inputs over the declared https:// URL only (k295Download for whole files, k295RangeBytes for the IonStar zip
members).

## Change (docs/qa/workflow-execution/kit/kit-295/ only)

- k295-lib.R: for URLs on https://ftp.pride.ebi.ac.uk/ only, k295Download and k295RangeBytes try the declared URL, then
  the same path over http://, then ftp://. Other hosts keep the single declared URL. A 30 s connect timeout was added to
  these calls. Attempts and backoff are unchanged (8 download attempts, 5 range attempts, same sleeps). For http/https
  the 206 check and the HTTP-200-ignored-range refusal are unchanged; for ftp a range read is accepted only when curl
  exits 0 and the file size equals the requested length. The scheme that served each read is written to the existing
  download log (K295_DL_LOG) and kept in K295_STATE$scheme.
- fetch-check.R (new): fetch-only lifecycle for the inputs of the cox-full and ion1-full cells (cox_zip and its two
  members, both FASTA files, the four IonStar zip members); writes fetch-check.tsv (member, bytes, sha256_match,
  scheme, seconds) and the download log. No data values, no cell run.
- No URL list, members file, hash, scorer, plan, prediction or other behaviour changed.

## sha256 pins (for declaration section 8)

| file | sha256 |
|---|---|
| k295-lib.R (was 18570182ae59...a9412 at 759d4abd5 and 9df15aeb5) | ec7a850ae1a646bd5841347c8fa419dab0c376fa91be1f8791c82e728c83a06e |
| fetch-check.R (new) | 98d141ee00ab8061c027fa049b6ba7494aee10e350c56e24a647324f6fad30b8 |

## Why the bytes cannot change

Every file used is verified by size and SHA-256 against the declared manifest (k295Download with k295.expected;
k295FetchZipMembers / fetch-check against the members files), and the zip members are also CRC-checked on inflation.
A different transport that delivers different bytes fails those checks; it cannot pass altered data.

## Run branch

k295-run-fetchfix = 9df15aeb5 plus only the three files of this folder listed above (note included): commit 1e223c96b0a29f632454d5d6ed1febdd68cbc20c (its copy of this note omits the id, which cannot name itself).
Code desk-checked only (no R on the authoring laptop); the lifecycle
request k295-fetchcheck-1 is the first execution.

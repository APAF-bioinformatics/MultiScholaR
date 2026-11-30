# Pre-port DIA instrument run, run 46375595754 (request wjdia-pre-20261130; run-k237-journey 3631ea3e; commit under test 0081d5f9) against outcome-r18.md 13

An instrument run: never cited, not evidence; K10 in force. Facts as printed; classification by the declaration's reading rule only.
No image is committed; the artifact is not deleted (30 days).

**Early check.** Job log: "package commit 0081d5f9adabf6f9b1b3d7b718ec4acdec7d6978; the request's commit under test
0081d5f9adabf6f9b1b3d7b718ec4acdec7d6978"; planted_commit_check pass, commit_check pass; workflow_diff_sha256 e3b0c442... (the empty diff).

**Fetch.** fetch-journey-log.sh: 110 tables, 97 hashed (93 match_crlf, 4 match_lf), 13 not_compared (the MSR-line blocks), 0 differ.
compare-journey-artifact.sh: exit 0; 612 files = index.tsv data rows (611) + 1; every listed file present with its bytes and SHA-256; none unlisted.
KIT284 lines (job log): `KIT284 files by kind: .json 237, .log 75, .png 203, .tsv 89, .txt 8`; `KIT284 check ok: 612 files, all of the
declared kinds`; no `KIT284 problem` output line.

**Did the new code parse and run?** Yes. The journey step succeeded; no inner-fatal file; no "driver error while judging" row; no R
error in the tables or the log (the one "Error in" line is the product's S9 offline-refusal message).

**Run.** conclusion success; Windows job 07:41:05Z to 08:49:26Z = 68.35 job-minutes = 4.56 core-hours (expected 74 / 4.9, ceiling 130 / 8.67).
Journey step 08:18:38Z to 08:49:14Z = 30.6 minutes (of its 80). Spans: evidence 08:19:20Z to 08:30:20Z = 11.0 minutes (deadline 30; label-free
6.9, DIA 2.2, limpa 1.9); WL' part 08:30:20Z to 08:49:12Z = 18.87 minutes (deadline 45).

**verdict.txt.** "WJ' evidence: 27 pass, 16 fail, 0 recorded (WJ-1 to WJ-6)"; "WL' at this commit: instrument proven (22 pass, 0 fail, 1
recorded)"; "WL-5 not passed: the DOM signals may not be relied on"; "outbound row: case 1 of the six-case table"; "WL-5 not passed at
this commit: WJ' relies on DOM signals WL-5 did not confirm (stop rule 1); not cited until the coordinator rules". As declared
("WL' ... proven", "WL-5 not passed", "not cited").

**Per session**
- `WJ-prot_lfq` (user mode, 20 rows): S1 to S8.3 complete (S6.1 117.5 s), S9 refused (the declared offline refusal, 62.1 s), S9.d and
  S10.1 to S10.5 complete. WJ-1, WJ-2, WJ-3, WJ-5 pass (and WJ-4 n/a).
- `WJ-prot_dia` (12 rows): S1 5.2 s, S2 8.9, S3 10.3, S4.1 Q-Value Filter 16.1, S4.2 Protein Evidence 16.5 complete; S4.3 Precursor Rollup
  `refused` after 60.9 s with "Error applying precursor rollup: native DIA rollup requires Linux x86_64 with 80-bit long double" (the K10
  text); S5 to S10 `not_reached`. S2: detected format "DIA-NN | Confidence: 100%", `dia_route` rendered "DIA", mixed-species box rendered FALSE.
  Rendered S4 sub-tabs: Q-Value Filter > Protein Evidence > Precursor Rollup > Intensity Filter > Sample Quality > Replicate Filter > Imputation.
  Rows: WJ-1 fails (last action not reached, no named files, no N1 to N3, no S9 download), WJ-2 fails at S5 to S10 (the route ended at S4.3),
  WJ-3 fails (no download), WJ-5 passes, WJ-6 (a) fails twice (Precursor Rollup refused, workers "controller"; Sample Quality no row) and WJ-6 (b)
  fails (no analysis_record.json): all as declared.
- `WJ-prot_dia_limpa` (11 rows): S1, S2 (9.1 s), S3 complete; S4.1 Q-Value Filter complete 16.5 s (DOM only, by its own done text); S4.2
  Precursor Rollup `refused` after 60.9 s with the identical K10 text; S5 to S10 `not_reached`. S2: `dia_route` rendered "DIA", "S2 DIA-NN workflow
  radio after the set" = "DIA_LIMPA" (D4's read-back). Rendered S4 sub-tabs: Q-Value Filter > Precursor Rollup > Log2 Matrix > Peptide Accession
  Cleanup. WJ-6 (a) and (b) fail, WJ-1 and WJ-2 fail as for DIA: as declared.
- WL': WP1 complete to S8 (WL-5 pass: 9 agree, 4 DOM only). `WP5-prot_dia`: S1 to S4.2 "agree" (5 agree, 0 DOM only), S4.3 refused with the K10
  text, S5 on not reached; WL-5 fails "S8 not reached". `WP5-prot_dia_limpa`: S1 to S4.1 "agree" (4 agree), S4.2 refused with the K10 text; WL-5 fails
  "S8 not reached". `WPu-prot_dia` and `WPu-prot_dia_limpa` (user mode to S2): S1 and S2 complete (dom_only). All as declared.
- Chooser (WL-0u): 3 rows, all pass: prot_dia "S2 complete; chooser selections 2 of 2", prot_dia_limpa 2 of 2, prot_lfq 2 of 2.
- WL-0 12 pass + 1 recorded (DROP for R's attempt yes, first found 25 s after the attempts); WL-2, WL-3, WL-D, WL-M 1 each, WL-4 3: pass.

**Findings (12).** F01 WJ-prot_lfq S9 kind 1 (declared offline refusal). F02 WJ-prot_dia S4.3 kind 1, F03 WJ-prot_dia_limpa S4.2 kind 1, F11
WP5-prot_dia S4.3 kind 1, F12 WP5-prot_dia_limpa S4.2 kind 1: the K10 refusal (declared). F04 to F10 the planted WL' events (WP1 S6.2 kind 3, S8 kind 3,
S8.3 kind 4 planted; WP2 S1 kind 1; WP3 S2 kind 1; WPd S2 kind 5; WPm PM kind 1 planted). No NEW finding; no kind 2 to 6 in a WJ session.

**Withheld.** `WJ-prot_lfq-study_parameters.txt` (23,244 bytes; by name and a forbidden string) and `workflow-diff.txt` (0 bytes, e3b0c442...). No other file.
`review-index.tsv` has no rows (the known `k233ReviewIndex` defect; `derive-review-index.py` derives it offline). No internal-package name, token
shape or token name in the committed tables.

**Classification by the reading rule.** Nothing differed from section 13: no refusal before the rollup; the message at the rollup is exactly K10's
text on both DIA routes; no driver or selector fault was shown (no instrument fault). Not shown, because the run stops at the rollup: S4.3 onward on
DIA, S4.3 onward on limpa (Log2 Matrix, Peptide Accession Cleanup and the protein QC by their done texts), S6 to S10 on both, WJ-6 (b), the DA and
report file names.

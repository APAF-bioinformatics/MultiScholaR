# WJ' rehearsal, run 46350747223 (request wjr-20261130; run-k237-journey 7d6453ad; commit under test 9538733f), read against outcome-r18.md section 10

A rehearsal: never cited as evidence. Facts as printed; classification only where section 10 states it. Folder holds the
fetched tables (no images); the artifact is not committed and not deleted (30 days).

**Run.** conclusion success; Windows job 04:02:56Z to 05:34:57Z = 92.0 job-minutes = 6.13 core-hours (expected 6.4, ceiling 9.3).
Set-up to the journey step 37.2 min (to 04:40:10Z); the journey step 04:40:10Z to 05:34:40Z = 54.5 min against its 90-minute
timeout (nothing was cut: the evidence part ended at 23.6 min of its deadline 40, the WL' part at 30.2 min of its 45; the
step's 90 bounds the journey step, not the 92-minute job); journey check, log, upload check and upload 05:34:40Z to 05:34:52Z in 12 s.

**Fetch.** fetch-journey-log.sh: 198 tables, 180 hashed (172 match_crlf, 8 match_lf), 16 `not_compared` (the MSR-line blocks);
0 differ. compare-journey-artifact.sh: exit 0, 1138 files = index.tsv rows (1137) + 1; every listed file present with its bytes
and SHA-256; none unlisted; the 16 zero-byte files listed are all present (so the declaration's zero-byte note was not needed).

**KIT-284 lines (job log).** `KIT284 files by kind: .json 435, .log 191, .png 332, .tsv 161, .txt 19`;
`KIT284 check ok: 1138 files, all of the declared kinds` (K = index.tsv data rows 1137 + 1); no `KIT284 problem` output line
(the only occurrence of that text is the script's own echoed source line). Upload: step `journey-results` success, 54 MB on disk.

**verdict.txt.** "WJ' evidence: 48 pass, 0 fail, 0 recorded (WJ-1 to WJ-5)"; "WL' at this commit: instrument proven (23 pass,
0 fail, 1 recorded)"; "WL-5 passed on every route"; "outbound row: case 1 of the six-case table"; "WJ' may be read: its steps
are results (VAL-223)". Rows: WJ-1 37 pass, WJ-2 4, WJ-3 1, WJ-4 2, WJ-5 4; WL-0 12 pass + 1 recorded (the DROP, yes, first
found 25 s after; probe github.com 20.169.109.160 443), WL-0u 4, WL-2, WL-3, WL-D, WL-M 1 each, WL-4 3, WL-5 4.

**Per route (user mode, whole route; section 10.3 predictions).**
| Route | steps (rows) | outcomes | seconds | S6.1 |
|---|---|---|---|---|
| label-free WJ-prot_lfq | 20 | 19 complete, S9 refused (the offline refusal, declared) | 357.9 | complete, 120.7 s |
| lipid WJ-lipid_canonical | 19 | 18 complete, S5.4 refused (K12) | 325.0 | complete, 104.6 s, no S6.1w |
| metab WJ-metab_lc | 19 | 18 complete, S5.4 refused (K12) | 316.7 | complete, 101.6 s, no S6.1w |
| trx WJ-trx_screen | 13 | 13 complete | 206.4 | complete, 79.3 s |
WJ-3: S9 download 471 bytes, opens as a zip, entry `enrichment_analysis_summary.txt`. S10.3 report, S10.4 download, S10.5 export complete on all four.

**Findings (12; WJ sessions 3).** WJ sessions: F01 label-free S9 kind 1 (declared: offline refusal); F02 lipid S5.4 kind 1 and F03 metab
S5.4 kind 1 (declared: K12). WL' sessions: F04 to F12 the planted and K12 findings as in 46342170794 (WP1 S6.2 kind 3, S8 kind 3,
S8.3 kind 4 planted; WP2 S1, WP3 S2 kind 1; WPd S2 kind 5; WPm PM kind 1; WP5-lipid and WP5-metab S5.4 kind 1). No NEW finding.

**Wait rows (C1).** No `S6.1w` row in any session. Observations ("H-1 idle ... after ... s; last look ...; seen disabled for ..."):
WJ-lipid: "H-1 idle not reached: An error occurred while waiting for Shiny to be stable after 15.0 s; last look: enabled after 0.5 s;
seen disabled for 0.5 s". WJ-metab: "H-1 idle reached after 14.8 s; last look: enabled after 0.0 s; seen disabled for 0 (never) s".
WP5-lipid and WP5-metab: the same "not reached ... after 15.0 s; ... enabled after 0.5 s; seen disabled for 0.5 s" as WJ-lipid.
WJ-trx and WJ-prot_lfq carry no such observation (no H-1/H-2 on those routes). No refusal of the first press occurred, so K14
(C2 wording) was not met in any of its three cases. WP5-trx S6.1 complete 78.6 s; WP5-lipid 105.8 s; WP5-metab 107.3 s.

**Numbers (recorded, not judged, not citable).** label-free N1 400 proteins / 10 samples, N2 19 = 19, N4 19 = 19; metab N2 0 = 0;
trx K222 6 = 6.

**Spans.** evidence 04:40:52Z to 05:04:29Z = 23.62 min (deadline 40): label-free 7.1, lipid 6.3, metab 6.2, trx 4.0 min. WL' part
05:04:29Z to 05:34:38Z = 30.15 min (deadline 45).

**Withheld (withheld.tsv).** The four `*-study_parameters.txt` copies (5076, 5067, 23244, 2315 bytes) by name (the label-free one also
for a forbidden string); `workflow-diff.txt` 0 bytes, sha256 e3b0c442... (the empty workflow diff, J01's empty-diff path ran).

**Public log.** The tables hold no internal-package name, token shape or DEPS_READ_TOKEN. `review-index.tsv` has no rows (the defect above: check 10.3 (c) was vacuous); the artifact holds 332 PNG files, all
listed in index.tsv and matching.

**Unpredicted?** No verdict outside the declaration: every row passed as predicted. One unpredicted OBSERVATION (not a verdict): against 10.3's "H-1 idle reached after <s> s", H-1 reached its 15 s timeout on
three of the five S6.1 observations (reached at 14.8 s on one); the button was seen disabled for 0.5 s on those three and
never on the fourth. Reading rule: outcome.md 11.1.

Correction (audit, 2026-11-30): `review-index.tsv` is empty because of a defect in KIT-233's `journey.R` (`k233ReviewIndex`
matches entries ending in ".png", but every entry is "<file> <sha256>"), not because there was nothing to check; check
10.3 (c) was therefore vacuous. The index is derived offline by `derive-review-index.py` (outcome.md 11.4).

# KIT-237 rehearsal at cf61aea46: outcome (2026-12-02)

REHEARSAL AT cf61aea46 (v0.9-staging head). Not the paper's evidence. Predictions: `predictions.md`. Run table: `runs.tsv`. Journey tables: `journey-46729861118/` (fetched with fetch-journey-log.sh; 121 tables, hashes matched).

## Runs
| Run | What | Result | Job time | Core-hours |
|---|---|---|---|---|
| 46729868253 (v0.9-staging, stage full, windows, encrypt option) | (a) installer + Windows lanes | conclusion failure at the GUI-entry lanes step only; everything else success | 132.0 min (ceiling 150) | 8.80 |
| 46729861118 (run-k237-journey, stage journey, request kit237-rehearsal-20261202) | (b) journey WJ' prot_lfq + lipid_auto, WL' | success; verdict "WJ' evidence: 25 pass, 0 fail, 0 recorded; WL' instrument proven (21 pass, 0 fail, 1 recorded); WL-5 passed; outbound case 1; WJ' may be read" | 52.7 min (ceiling 130) | 3.51 |
Total 12.31 core-hours (ceiling 18.7). One send each; no re-send.

## (a) per step
Installer built (MultiScholaR-Setup-0.9.0.exe, 820,246,007 bytes); P4 path lengths pass; KIT-282 encrypt step and `k282-upload` pass (first Windows run of the openssl steps; artifact kit282-windows-installer-encrypted, 820,246,842 bytes, 1 day; not downloaded here); silent per-user install pass; P3 lifecycle pass; browser e2e lanes all pass (lipid 88, metab 190, trx 16, DIA 42, DIA limpa 86, enrichment 98, TMT/LFQ 162); figure paths both variants pass. GUI-entry lanes FAIL: stored-reference digest mismatches (below).

## (b) per journey step (user mode)
prot_lfq: S1, S2, S3, S5.1-5.4, S6.1 (70.8 s), S6.2, S7, S8.1-8.3, S9.d (download), S10.1-10.5 complete; S9 enrichment `refused` (kind 1, offline, expected). lipid_auto: S1-S3, S5.1-5.3, S5.5, S6.1 (64.7 s, first press, ruv_mode set to automatic: the `ruv_corrected` figures were written), S6.2, S7, S8.1-8.3, S10.1-10.5 complete; S5.4 `refused` (K12, expected). WJ-3 (S9 zip opens) pass; WJ-4 (S6.1 first press, no `S6.1w`) pass; H-1 idle after 9.4 s, Run button never seen disabled. Findings 10: two expected (S9, S5.4) and eight planted by WL' (WL-2, 3, 4, D, M). No new finding.

## Defects and candidates for tickets (nothing fixed in the product)
1. GUI-entry lanes fail on Windows (D-GUI): digest mismatches against stored references: prot_dia 15/29, prot_dia_limpa 16/22, prot_tmt, prot_lfq, prot_lfq_fragpipe 16/21, metab (3 lanes) and lipid_canonical 19/16 (passed/failed expectations). Same family as run 46328914344 (lipid and metab 19/16 identical to Linux), now with DIA lanes added (steps_differing 29 and 22; `raw_data_s4`, `dynamic_qc_tabs` digests). This is the K6/K9 re-record family, not a new defect; it makes the step, hence run (a), end failure whatever else is fine, and the KIT-282 gate reads "lanes: failure: 100" (upload still allowed by design). Ticket candidate: re-record the Windows stored references, or classify them, before the release run, or the real KIT-237 run is red by construction.
2. trx_screen GUI-entry lane errors: "Can't access reactive ... its module session has been destroyed" (known K7/R2, test helper `tests/testthat/helper-gui-entry.R`; its browser lane passes at 16). Still open.
3. Instrument gap in the new route code (mine): `docs/qa/workflow-execution/kit/kit-237/journey-route-omics.R:437` records "S6 rendered defaults" (read `ruv_mode=skip`) before the explicit set (line 442-443 `k233Set(... norm("ruv_mode"), route$ruv_mode)`); there is no read-back after the set. That Automatic ran is shown only by `actions.tsv` (set) and the written `*_ruv_corrected_*.png` files. The real run should read the radio back (as the limpa radio is in the DIA routes).
4. Process notes: stage `journey` only dispatches on `run-k237-journey` and needs the request and route files merged there; merging staging into it conflicts in `docs/qa/workflow-execution/kit/kit-237/outcome.md` (resolved by taking staging's). The requested worktree path /home/doktersmol/Projects/APAF/MultiScholaR-kit237 already held the `kit-237` worktree, so this rehearsal used MultiScholaR-kit237-rehearsal. GitHub API rate limit (403) was hit by polling once; no run was affected.

## What the real run on the release commit should expect (coordinator note, 2026-12-02)
When KIT-304 lands, the proteomics and transcriptomics routes open on the groups_all_features design by default, and limpa's RUV-mode radio is hidden. This rehearsal ran on today's staging head and shows the LEGACY default: proteomics `ruv_mode=automatic ruv_design_panel_present=FALSE` (observations.tsv), lipid default `skip` (KIT-294). On the release commit the design step, the "S6 rendered defaults" observation, the limpa route's S2/S4 radio read-back (D4) and the WJ-6 (b) rows must be re-read against the new default; step counts and seconds may move. Do not compare release-run numbers with this run's.

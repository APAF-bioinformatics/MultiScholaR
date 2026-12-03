# KIT-237 REAL run at 2fe37708 (0.9.1 release head): outcome, 2026-12-02

REAL RUN at 2fe37708313536ef6b31370de0b410178143913e (paper evidence). Predictions: `predictions.md` (committed 8965f9f0 and 2aa9cc53 before any dispatch). Driver journey.R 76e4b519; route files at route_commit 2aa9cc53 (kit-237). Request `requests/kit237-real-20261202.json` on run-k237-journey 7b01ef55b (package commit by merge base = 2fe37708, package paths byte-equal). Journey tables: `journey-46833750803/` (237 tables; 218 hashed ones matched, 19 not compared by design). Lane tables: `lane-tables.txt`; lane classification: `lane-classification-real.tsv`; sva: `sva-install.txt`.

## Runs
| Run | What | Conclusion | Job min | Core-h |
|---|---|---|---|---|
| 46833755998 (v0.9-staging) | (a) stage full windows, encrypted installer | failure at the GUI-entry lanes step only | 155.3 (declared ceiling 150: exceeded by 5.3) | 10.35 |
| 46833750803 (run-k237-journey) | (b) journey WJ', gui_entry and e2e true | failure at the GUI-entry lanes step only; journey step, check, log and upload check success | 160.3 (ceiling 250) | 10.68 |
| 46833761062 (run-k237-linux at 2fe37708) | (c) stage full linux | failure at the GUI-entry lanes step only, both runners | 76.0 + 44.4 = 120.4 (ceiling 130) | 8.02 |
Total 29.05 core-hours of the 40 ceiling. One send each; no re-send. Module CI runs started by my pushes were cancelled.

## (a) installer
Built 820,246,007 bytes; `kit282-windows-installer-encrypted` uploaded (820,284,410 bytes, to the laptop-only key; not downloaded; token never printed). About lines recorded are "MultiScholaR 0.9.1", "Commit: 2fe37708..." (release line: no "test build" line). sva 3.60.0: `sva-install.txt`. Lifecycle, e2e lanes (lipid 88, metab 190, trx 16, DIA 42, DIA limpa 86, enrichment 98, TMT/LFQ 162) and both figure-path variants pass, as predicted.
(c) Linux: archive MultiScholaR-0.9.1-linux-x86_64.tar.gz built on the release line (About "Commit: 2fe37708"), nothing uploaded (by design, VAL-464), so no Linux artefact exists. Linux e2e on ubuntu-22.04: metab 190, trx 16, DIA 42, DIA limpa 86, enrichment 98, TMT/LFQ 162 pass; lipidomics-canonical 14 passed, 1 skipped (see item 2 below).

## (b) journey (user mode)
Verdict: "WJ' evidence: 60 pass, 0 fail, 0 recorded (WJ-1 to WJ-6); WL' instrument proven (24 pass, 0 fail, 1 recorded); WL-5 passed on every route; outbound case 1; WJ' may be read". Steps: all complete except S9 (prot_lfq, offline refusal) and S5.4 on the three lipid/metab sessions (K12): exactly the predicted findings (14 findings: 4 expected, 10 planted by WL'). S6.1 completed on the first press on all routes: prot_lfq 109 s, lipid_canonical 61.2 s, lipid_auto 119.4 s, metab_lc 69.5 s, trx_screen 72.8 s. Label-free significant count 17 (N2 = file = report sentence). Read-backs: prot_lfq `ruv_design=groups_all_features` (panel present TRUE); trx_screen `ruv_design=groups_all_features`; lipid_canonical and metab_lc `ruv_mode=skip ruv_design=absent`; lipid_auto `ruv_mode=automatic` read back after the set.
Prediction misses (no defect): (i) I predicted `ruv_mode=absent` on prot_lfq and trx_screen; the mode input is still in the page and reads `automatic` beside the design selector. (ii) lipid_auto: "H-1 idle not reached: error waiting for Shiny to be stable after 15.0 s; Run button seen disabled for 5.0 s" (the other sessions reached idle in 12 to 13 s): the explicit Automatic choice keeps the session busy for more than 15 s before the press; the press still completed first time (WJ-4 pass). Recorded, not judged.

## GUI-entry lanes: every red step classified
All three jobs fail only at the GUI-entry lanes step. Windows (a) and (b) show identical lane counts and the same 138 keys; against the rehearsal's 137 keys exactly ONE key is added, `prot_dia_limpa outputs proteomics_workflow-normalization-ruv_covariates_panel digest` (lane 16/22 to 14/24), which is KIT-304's own predicted move (VAL-518, item 19: 79/114 to 77/116). Every other key is in the rehearsal's classification (stored-reference family deferred to the VAL-410 re-record; trx_screen K7 on Windows). ubuntu-22.04 equals Windows key for key outside trx_screen. Nothing in KIT-301, 303, 305, 306's lists touches these lanes (KIT-305 and 306: "no stored reference moves"; KIT-301 lists test files, not lane references). No new red step in kind.

## Items for the coordinator (not product defects found by this run, but not predicted)
1. Run (a) exceeded its declared ceiling of 150 job-minutes (155.3); the total stays well inside 40 core-hours.
2. **ubuntu-22.04 lipidomics-canonical e2e lane was skipped** (14 passed, 0 failed, 1 skipped; "shinytest2::AppDriver can not be initialized as {chromote} can not be started"; 74 of 88 expectations not run). A runner-side browser start failure with no result, not a product result; the same lane is 88/0 on Windows (a) and (b). Not re-sent: a new dispatch needs your word (VAL-54: a mechanics failure with no result may be re-sent, at most three times). The paper's Linux lipid e2e count is therefore missing from this run.
3. ubuntu-24.04 shows 5 extra metab DA long_annot digest keys against 22.04; the same 5 were on 24.04 in run 46623571938 (platform difference, not new).
4. Read-back caveat: the install log shows sva 3.60.0 through the downloaded package file name (`sva_3.60.0.zip`/`.tar.gz`) and the install lines, not through a separate version row.

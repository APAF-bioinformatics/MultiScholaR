# Early Windows qualification of 0.9.2 staging: predictions, committed before the dispatch

Bounded item (AGENTS.md). Outcome: find Windows-only defects on current staging before the 0.9.2 release build
(VAL-410 (2) precedent: the Windows build starts early). Files: this folder only; no R/ edit. Exit: the run read,
per-lane verdicts recorded against these predictions, spend booked. Ceiling 40 core-h, one correction pass.

Commit under test: origin/v0.9-staging 3f297bb0983de234e2aceb620ce25d3b72b445df (KIT-302, KIT-313 head B, KIT-318,
KIT-319, KIT-320 merged; KIT-316 pending). Closes the Windows half of KIT-302 A6 (DISPATCH-STATE, KIT-302 MERGED d549238b7).

## Workflow and inputs

One dispatch: `.github/workflows/distributable.yml`, stage `journey`, platform windows, on ref `run-k237-journey`
(the stage only runs there), input `journey_request` = `win092-early-20261206`
(`docs/qa/workflow-execution/kit/kit-237/requests/win092-early-20261206.json`, a new name, one commit). The request is
the real-run-2 request (kit237-real2-20261203: WJprime, user mode, five routes, e2e true, gui_entry true, 100 + 50 min,
timeout 160) with `commit_under_test` = the staging head above and `route_commit` 5e33a1b7555d82cc128d1a011f45e934a768272c
(the latest route files, KIT-315). The run branch is origin/run-k237-journey plus a merge of this branch (package
source equals staging; fast-forward push).

Why this one stage and not a separate stage full: stage journey runs, in the one Windows job, the same steps as stage
full (library, shell, installer, silent install, P3 lifecycle, GUI-entry lanes including the eleven run-lanes.R lanes,
the browser e2e lanes) and then the journey, and uploads the tables (journey-results, 30 days, journey-out/ only,
no installer). Real run 2 needed a second full dispatch only for the encrypted installer; this run does not ask for it.
No installer is uploaded: `encrypt_windows_installer` stays false (it is accepted only on refs/heads/v0.9-staging,
and the stage journey adds no installer upload). No secret is printed.

## Lanes and expected outcome (last Windows run: KIT-237 real run 2 on 5319416e, runs 47037633723 and 47037628074)

| Lane | Prediction |
|---|---|
| Plan job (guard, request check, commit check) | pass |
| Installer build, install per user, product tree check (val_product_tree_mismatch then _ok) | pass |
| P3 lifecycle (three passes) | pass |
| e2e lanes (lipidomics-canonical, metabolomics-lc-gc, transcriptomics-screen, proteomics-dia, proteomics-dia-limpa, proteomics-enrichment, proteomics-tmt-lfq) | all pass; counts as 88, 190, 16, 42, 86, 98, 162 unless a KIT since 5319416e legitimately changed a test count (classified against those tickets before it is called a defect) |
| GUI-entry lanes, ten existing (prot_dia, prot_dia_limpa, prot_tmt, prot_lfq, prot_lfq_fragpipe, metab_lc, metab_gc, metab_combined, lipid_canonical, trx_screen) | step red on the known stored-reference drift (138 keys at 5319416e; trx_screen K7 on Windows; the re-record is owed). New drift from KIT-313 head B, KIT-318, KIT-319, KIT-320 (record fields, labels) is expected in the same family and is classified by key, not called new by itself |
| GUI-entry lane 11, kit302_psm_reader (KIT-302 reader-level lane) | pass (the Linux counts and protein-table digest reproduced by the installed R on Windows; backslash and drive-letter Spectrum File names, quoted header). lane-summary lists eleven lanes |
| Journey WJ' routes prot_lfq, lipid_canonical, lipid_auto, metab_lc, trx_screen, then WL' | pass: verdict "instrument proven", WL-5 passed, 60 pass / 0 fail (real run 2 had 60/0). Risk named: route files predate KIT-313 head B / VAL-643 (groups_all_features pre-selected in lipid and metabolomics) and KIT-319 (hint); a route step that waits on a changed screen is an instrument drift, not a product defect, and is judged by the step record |
| Windows-only product defects | none predicted |

Known-red rule: the job is expected to end red because of the GUI-entry stored-reference step, as in every run since
2fe37708. That is the predicted outcome, not a failure of this item.

## Spend projection

Records: core-h = job-minutes x 4 / 60 (real run 2: Windows job 164.8 min = 10.99 core-h, 167.7 min = 11.18 for the
full dispatch; the records did not use a Windows multiplier). This run: one Windows job, expected 160 to 165 min =
10.7 to 11.0 core-h; ceiling 160-min step timeout + set-up, 175 job-min = 11.7 core-h. One correction pass (a
mechanics re-send under VAL-54, no result) would double it: 23.4 core-h. Both under the 40 core-h ceiling.

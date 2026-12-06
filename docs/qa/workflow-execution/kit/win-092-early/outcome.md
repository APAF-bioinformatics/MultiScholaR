# Early Windows qualification of staging 3f297bb09: outcome

Run 47585178225 (distributable, stage journey, windows-2025, ref run-k237-journey 29329794c = origin run branch + this
branch; package source equals staging 3f297bb09; request win092-early-20261206). Nothing uploaded except journey-out
(journey-windows artifact 15965252761); no installer upload; encrypt_windows_installer false. Read from the artifact
tables only (copies in journey-47585178225/); no job log or console line was read.

| Lane | Prediction | Result |
|---|---|---|
| Plan, build, installer, silent install, product-tree check, lifecycle | pass | pass (all steps success) |
| e2e lipid 88, metab 190, trx 16, DIA 42, DIA-limpa 86, enrichment 98, TMT/LFQ 162 | all pass, same counts | all pass, counts identical, 0 failed |
| GUI-entry lanes step (ten existing lanes) | red, stored-reference drift | red as predicted: prot_dia 15/29, prot_dia_limpa 14/24, prot_tmt 16/21, prot_lfq 16/21, prot_lfq_fragpipe 16/21, metab_lc/gc/combined 15/20, lipid_canonical 15/20; every lane reports a record and differing steps (the drift family). trx_screen: 0 passed, 1 error, 2.5 s, no record (the known K7, trx_screen under testServer on Windows) |
| GUI-entry lane 11, kit302_psm_reader | pass | pass: 42 passed, 0 failed, 0.5 s; eleven lanes listed. KIT-302 A6 Windows half met |
| Journey WJ' (prot_lfq, lipid_canonical, lipid_auto, metab_lc, trx_screen) | 60/0 | 60 pass, 0 fail, 0 recorded; WL' instrument proven (24 pass, 0 fail, 1 recorded: the firewall DROP attribution); WL-5 passed on every route; WJ' may be read |
| Windows-only product defects | none | none seen |

Drift counts per lane against real run 2 (discrete_differences) rose for the stored-reference lanes (prot_dia 56 to 85,
prot_dia_limpa 104 to 128, prot_tmt 30 to 51): consistent with record and label changes from KIT-313/318/319/320 since
5319416e. This was not classified key by key (that needs the lane record files, which the run does not upload); the
re-record owed since VAL-410 covers it. Findings table: only the known S9/S5.4/planted/design-builder rows (kind 1/3 as
in real run 2).

Spend: Windows job 134.5 min = 8.97 core-h (x4/60, the records' rule); plan 5 s; no correction pass. Ceiling 40 not approached.

# KIT-237 rehearsal at cf61aea4 (v0.9-staging head, 2026-12-02): predictions, written before any dispatch

REHEARSAL AT cf61aea46. Not the paper's evidence, never cited. The real run is on the release commit, after KIT-286, 301, 303, 304 and 305 merge.

## Bounded work item
Outcome: find Windows installer and journey problems now. Files: this folder, and the journey route files (`journey-route-omics.R`: route `lipid_auto`, K294-02's one explicit Automatic lipidomics run; `journey-win.R`: the two id lists that name the lipid routes). Nothing under R/, tests/, inst/, packaging/, .github/. No product fix. Exit: both runs read, defects listed with file:line.

## Dispatches (the mechanism KIT-285 and KIT-282 used)
- (a) installer: `gh workflow run distributable.yml --ref v0.9-staging -f stage=full -f platform=windows -f encrypt_windows_installer=true` (the KIT-282 option is accepted on the release line only). Builds the NSIS installer, installs it per user, runs lifecycle, GUI-entry lanes, e2e lanes including DIA (KIT-285). Encrypted upload to the laptop-only key only (1 day); DEPS_READ_TOKEN never printed; not downloaded by this rehearsal.
- (b) journey: stage `journey` on `run-k237-journey` (the only ref the stage accepts), request `kit237-rehearsal-20261202`, run WJprime in user mode, routes `prot_lfq` and `lipid_auto`; run-branch = origin/run-k237-journey + merge of staging cf61aea4 + the route commit + the request. `gui_entry` and `e2e` false in the request: (a) runs those lanes on the same commit. The driver, request validation and upload checks are the existing ones; the stage uploads only KIT-284's `journey-results`.

## Predictions
(a): installer builds (about 780 MiB), silent install, lifecycle three variants pass, browser e2e lanes pass (lipid 88, metab 190, trx 16, TMT/LFQ 162 as in 46328914344; DIA 42, 86, enrichment 98 as in KIT-285's last runs), encrypted upload written (first Windows run of the KIT-282 PowerShell steps: untested openssl paths are the likeliest fault). GUI-entry lanes: the stored-reference digest mismatches of run 46328914344 (lipid and metab 19/16, prot 19/18) are expected to remain and are not new findings; the step may end failure for that reason.
(b): lifecycle passes; WL-0 and the WL' rows pass as in the 2026-11-30 rehearsal 46350747223; WJ-2 prot_lfq complete S1 to S8, S10; label-free S9 zip opens (WJ-3, KIT-241 merged); lipid_auto S6.1 completes at its first press with ruv_mode=automatic read back (WJ-4); S5.4 refused (K12) on lipid; expected findings only prot_lfq S9 offline refusal (kind 1) and lipid S5.4 (kind 1). New unknowns: the first Automatic lipid run on Windows; the `lipid_auto` route code parse (no R here: the first run is the parse, a mechanics failure under VAL-54, at most 3 re-sends).

## Budget
(a) expected 110 job-min (7.3 core-h), ceiling 150 job-min (10.0 core-h). (b) expected 85 job-min (5.7 core-h), ceiling 130 job-min (8.7 core-h); journey step timeout 80 min (deadline 30 + WL' 45 + 5). Total ceiling 280 job-min (18.7 core-h). Core-hours = job-minutes x 4 / 60. One send each; a mechanics failure with no result may be repaired and re-sent at most 3 times (VAL-54); nothing is weakened.

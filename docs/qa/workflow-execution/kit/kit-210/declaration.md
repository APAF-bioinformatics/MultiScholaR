# KIT-210 declaration of the counted runs (committed alone, before any counted run)

Date 2026-12-01. Ticket KIT-210 r1.6 (`tickets/kit/KIT-210.md`, sections 5 to 7, 11 and 24), the owner's decisions VAL-144, VAL-152,
VAL-156, VAL-454 and VAL-455, the coordinator's rulings recorded in section 24, the audits `AUDIT-KIT-210-refresh-20261201`
(Re-checks 1 to 4, L1 read, L1 read 2) and `DIAG-KIT-210-l1-20261201`. The design (generator, shapes, masks, arms, estimands, feature
sets, primary endpoint, rules 1 to 4, families, kappa* fit and validation, H, seeds, bands) is **unchanged from ticket sections 5 to
6.10 and `declaration-draft.md` sections 2 to 5** (the draft as committed at the bound commit); this file adds what the lifecycle
changed, binds the code and fixes the plan. No threshold, workload, seed, rule or limit differs from the ticket.

## 1. Bound code

- **Bound commit (the last commit that changes a script):** `d4cf1a5b6b15d99f03032881143be8f23501b2c2`, on `kit-210-ruviiic-remedy`
  (merge da28214b of staging 6b062394 plus the KIT-210 commits listed in section 4). Every counted request's `package_commit` is the
  head of this branch recorded at its send in `runs.tsv`; commits after the bound commit change only records and this file (checked
  by `git diff --name-only <bound> <head>` at each send).
- Package: staging 6b062394. Staging since then differs under `R/`, `src/`, `inst/` and the lock only in `R/utils_omic_gui_config.R`
  (KIT-294, VAL-469: a GUI pre-selection) and DESCRIPTION; neither is on the RUV-III-C path, the filters, the DA or the scripts' calls.
  KIT-262's C1 (VAL-407) and KIT-291 are not merged. Re-checked 2026-12-01; re-check at each send.
- **Script SHA-256 at the bound commit:**
  - `sim-k210.R` a42a268bfc6ca76ca4c776681c25b3f5f7e9e4fa365dda712764f20623e5b246
  - `score-k210.R` e8ec1212cd7e26210901e5860f91e10441dada33ea005a290c389b6f66fc4b77
  - `ruviiic-ref210.R` 61b86b48c67c8d9b2dd36416242f44a085eefd921e430c2cac7e09c9b4f89add
- Runner for the simulation jobs: GitHub-hosted ubuntu-22.04, 4 cores, 16 GB, R 4.6.1, the snapshot library of the lock, reference BLAS,
  `extra_packages: ["sva"]`, one OpenMP thread, 4 workers.

## 2. The lifecycle L1, the runs and what is reused from which commit

| Evidence | Runs | Commit | Use |
|---|---|---|---|
| E1, E1'' (candidates off equals KIT-185), E10 (candidates on, KIT-185's seed base, replicates 1-3; filter counts and B, C*, A1 differ as predicted, KIT-217, KIT-280, KIT-224) | 46471465572 (l1-3), 46471472044 (l1-4), 46471478498 (l1-5), 46471484924 (l1-6) | ad88a713 | reused: the diffs after ad88a713 do not touch the candidates-off path (the `daTable` guard is conditioned on `candidates_on`; the scorer's compare modes are untouched) |
| l1-1 (proteomics lifecycle, D5, run-aligned) | 46514546448 | e918ee90 | reused at the later commit: the later `sim-k210.R` changes are `candidateB`, the part-B G2 row, `checkDaAssay` and `daAssays` (which takes the unchanged branch wherever no assay is absent; `da_errors` was 0 in l1-1) |
| l1-2 (lipid/metab lifecycle, sensitivity, part B) | 46531698975 | 0b483a52 | the part-B repairs at their own commit: 860 part-B statuses completed, 0 crashed, part-B G2 14 rows TRUE |
| l1-7 (scorer scale test) | 46514561799 (at e918ee90), superseded by the scorer proof | | |
| Scorer memory proof | 46538852082 (send 1: reduced run timed out at 65 minutes, an instrument defect), 46557649931 (send 2 at d56a435d) | scripts as the bound commit | all 19 scored files byte-identical between the full and the reduced reading; X8 TRUE; full peak 14.82 GiB, reduced peak 8.30 GiB |
| First sends (superseded where noted) | 46471452141 (l1-1), 46471457978 (l1-2: 126 part-B candidate arms crashed, L1R-01), 46471490749 (l1-7: scale test error, the `D` collision) | ad88a713 | recorded in `runs.tsv` with corrections |

## 3. Readings fixed by the owner and the rulings (carried into the scorer)

- **6.3, the empty table and the absent assay:** a candidate output with no row is an empty table (tested 0, power 0, FDP 0 by KIT-185's
  no-call convention, `lost` 1); with the candidates on, an assay absent from a DA input is left out of the object, so its features are
  "not called" (`daAssays`).
- **VAL-454:** C4a is kept. A unit where C4a loses every feature (`lost` = 1 in every scored replicate) is `unusable`, never `better` or
  `trade-off`; it adds no evidence to rule 2 (c). The tables show `lost` beside C4a's FDP and power (`unusable.tsv`, `unusable_units`).
- **VAL-455:** a unit where C4a is empty in some but not all replicates gives no FDP evidence of "materially better"; its other
  estimands count. No general few-features guard. The finding on C4a is stated as a limitation of the candidate, from arithmetic
  (MCAR 2 % on 180 runs: about 4 of 150 features observed in every run against a guard of 20); the replica tally over counted seeds
  was not used to decide.
- **E4':** C4b's W formed without its guard; pass when identical to the declared route's W, or when both refuse (k not below the controls).
- **Levels:** feature levels restored on every route with the candidates on (KIT-224); the candidates-off path keeps KIT-185's post-processing.
- **H** per data set (VAL-156); kappa* fitted on replicates 1-200, validated on 201-400 and out of design (6.6).

## 4. VAL-54 items and their send counts

| Item | Defect | Commit | Sends |
|---|---|---|---|
| E4' reading | a guard shortfall read as a W disagreement | 63102b72 | 1 |
| Scorer `E5rows` | name collision with the per-candidate `D` list | 13a2d2b6 | 1 |
| `base` alias | memory | 468c947b | 1 |
| Scale test mix | scale test did not carry the counted mix | 6262f724 | 1 |
| C4a empty input (`daTable`) | no-row input stopped the DA call | 0be7cda2 | 1 |
| X8 placement and cases | written before `scoreAll`; VAL-454 and VAL-455 cases | e3125d53, e918ee90 | 1 |
| Part B `candidateB` (L1R-01), part-B G2 (L1R-02), `daAssays` and `X_assay` (L1R-03) | 126 crashed lipid candidate arms; no G2 per part-B unit; assay-absent DA | 7ac2cc2f, b3e2bd79, and the `daAssays` commits | 1 |
| Scorer memory (column reduction, `--compare-scale`) | counted scoring near the 16 GB limit | 2db16e62, 5153583f, d84f0df6 | 1 (proof) |
| E5 reference read | reduced proof timed out (instrument defect) | d4cf1a5b | 2 of 3 |

The levels repair (52f60e96, 3c8f0cd0, ad88a713) belongs to the refresh, not to a VAL-54 item.

## 5. Scoring: runner, memory and the pre-declared fallback

- The counted scoring (SC) runs once on the **standard 4-core, 16 GB runner** with the column-reduced reading (`SCORE_COLUMNS`,
  26 columns; E5's determinism rows and reference read in full): proven value-identical (19 of 19 files byte-identical) with a peak of
  8.30 GiB against 14.82 GiB for the full reading on the 10.88 million-row synthetic counted mix. The margin rule was 11 GiB; the
  margin is met. No larger runner is used (run-tests accepts only ubuntu-22.04; no larger-runner label is configured or needed).
- Fallback, declared now: if the counted scoring is killed for memory or exceeds its timeout without a result, it is an instrument
  defect (VAL-54): first lazy reading of parts B, S and R, then the larger runner only with the coordinator's word.
- Scoring timeout: the scoring alone took 2,212 to 2,446 s on synthetic rows (generation, not needed for the counted scoring, took 835
  to 1,552 s, and the runner CPU varied: Intel Xeon Platinum 8573C in the first proof, AMD EPYC 9V74 in the second). The counted SC job
  is given **120 minutes** (about 2.9 times the measured scoring), ceiling 8 core-hours.

## 6. G3 from measured seconds and the counted plan

Measured seconds per replicate from L1 (candidates on, all masks summed; `timing-*.tsv`): P0 378, P0r 374, P1 482, P2 326, P3 815,
P4 1,159, P5 748, P4b 593, L1 48, L1b 45, L2 26, M1 77, M1b 98, M2 14, P0lo 376, P0hi 323. The planning rule is as ticket section 11: jobs
planned at most 170 script-minutes (R x seconds / 4 workers), timeout 1.5 times the plan and at most 260 minutes, 10 minutes of set-up.

| Part | Compute (core-hours) | Jobs |
|---|---|---|
| A: 14 cells x 400 and P0lo, P0hi x 200 (same seeds as the table: `210000000 + 10000 c + r`) | about 614.8 | about 61 |
| B (R = 100, seven cells, both routes) | about 47.5 | about 8 |
| Reported parts: sensitivity (P0, M2; R = 200), run-aligned (P0, P1, L2, M2; R = 400), determinism job | about 112 to 122 | about 12 |
| Scoring (SC) | about 2.5, ceiling 8 | 1 |

About 80 simulation jobs in one wave. **Expected about 830 core-hours, within VAL-152's accepted 811 by +2.4 %**; the coordinator's
stop line is **1,500**. G3: a cell whose first completed job runs more than 40 % over its plan is re-split at the same R (R is never
reduced); a job over 1.53 times its plan reaches its timeout and uploads nothing, a VAL-54 re-run.

## 7. The running ceiling (24.8 item 2)

Spent at the declaration: about 53 core-hours (step A 0.8; L1 23.2, 9.8, 1.7; the two scorer proofs 8.3 and 17.2 at actuals). Before
each counted request the running ceiling (spent at actuals + the ceilings of the requests still to send + this request's) is written to
`runs.tsv`; if the next request could take the total past 1,500 nothing is sent and the position is handed back. Before the counted
wave: about 53 + 1,160 (the ceiling of the planned jobs, 1.5 times plan plus the 25 % reserve of ticket section 11) = about 1,215.

## 8. Corrections and accepted limits

- The part-B corrections in `runs.tsv` (126 crashed arms in the first send and the e918ee90 re-send, read as clean in error).
- E10 is scoped to the bound commit: filter counts, B, C*, A1 and the DA columns differ from KIT-185's wherever KIT-217, KIT-280 and KIT-224
  changed the inputs; this is a finding, not a defect.
- RC2-02 accepted: `E4''_C3=C4b` rows exist only where C3 and C4b both returned, so a lifecycle guard refusal shows in `checks-*.tsv`.
- Part B's G2 counts crashed candidate arms only; a candidate's DA stop in part B (hidden by `tryCatch(daTable(...), error = NULL)`) is
  not counted, and part B's timing has no `da_errors`; part B is a reported part and L1R-03 removes the one known cause.
- The stale comment above E4''_none in `sim-k210.R` ("up to a constant per feature (R3)") remains; the code compares exactly.
- The per-unit `rows_sha256` of the lifecycle include `seconds`, so they cannot show identity across commits.
- Poulos et al. 2020 not read; one generator; synthetic data (ticket 14).

## Erratum of 2026-12-01 (the auditor's declaration check, DC-01 to DC-06; text and arithmetic only, no rule, threshold, seed, workload or limit changes)

- **DC-01.** Section 2 also lists run **46514551913** (the l1-2 re-send at e918ee90): superseded by 46531698975 at 0b483a52 (126 part-B candidate arms crashed there, L1R-01).
- **DC-02.** Full commit ids for section 4: L1R-01 `7ac2cc2f55ef2652646169870b7cef32ebf2c504`; L1R-02 `b3e2bd792d7e0e78d7e5d9359e6efbc254f2a6ac`; `daAssays` (L1R-03 a) `dd5d506501ddc8d4acb19287f3f91f0ed2d69d18`; `X_assay` `fdd18f32e98e7e3197cc510336ecdf0793c089e2`. Implementing commits of VAL-454 and VAL-455: `eee6e4f99e89da2edba92cc6e59c008d29a255ee`, `80e861ffcee0404e83b58c746d4948d87fb800fc`, `c99f4c92205ceed210cc4fd23467df07b869f856`, `e918ee90f14c5245ee9c941c7f71a3febb4ddd63`.
- **DC-03.** G3's outcome on L1's measured seconds per replicate against the costed estimate: two cells are more than 40 % over, **L1b 1.59 and M2 1.57**; every other cell is at most 1.24. As 6.9 provides, those cells' jobs are split from the measured seconds at the same R (the plan below already does), and the total ceiling stays below 1,500, so there is no stop. Section 6's counted-run sentence (re-split a cell whose first completed job runs more than 40 % over its plan) is kept for re-sends only.
- **DC-04.** Section 6's "reported parts about 112 to 122" included part B, which has its own row. Corrected: compute **about 726.5** core-hours (A 614.8 + B 47.5 + sensitivity 36.6 + run-aligned 27.0 + determinism 0.6); **expected about 835** (53 spent + 726.5 + set-up about 53 (80 jobs x 10 minutes x 4 cores) + SC 2.5); **running ceiling before the wave about 1,205** (53 + 1.5 x 726.5 + 53 + SC 8.7). The reserve is not a request and is not in the running ceiling; about 295 core-hours remain below 1,500 for VAL-54 re-runs.
- **DC-05.** The SC ceiling is 8.7 core-hours (120 minutes x 4 cores + 10 minutes of set-up), not 8.
- **DC-06.** Section 1's drift list also includes `packaging/r/install-library.R` (the same fastlimpadpc re-pin) and KIT-294's tests (`tests/testthat/test-kit294-lipid-metab-ruv-default.R`, `tests/testthat/test-omic-gui-config.R`); none reaches the counted runs, whose package is staging 6b062394. The bound commit still pins fastlimpadpc 0ad8c527 (before that repository's history was rewritten); the first counted jobs' set-up is watched, and a set-up that cannot fetch it stops the wave.

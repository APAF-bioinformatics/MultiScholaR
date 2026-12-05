# KIT-318 predictions (frozen before the lifecycle request and the pilot)

Written before any request of the section-6 check. Section 6 of `tickets/kit/KIT-318.md` r0.3 follows verbatim; "Fixed here"
adds what the section leaves to this file (F20, the owner's go of 2026-12-05, VAL-613 for the budget). It changes no margin,
cell or rule of section 6.

## Fixed here

- **Instrument:** `docs/qa/workflow-execution/kit/kit-318/sim/k318_paired.R` (modes `run` with `pilot`, `confirm`, `lifecycle`; `summary`).
  One `trxRuvGrid` per run with its defaults (`percentage_range = seq(5, 30, by = 5)`, `k_penalty_weight = 0.05`, as `trxChooseRuv`
  passes them in automatic mode); k = `grid$best$best_k`, controls = `grid$control_genes`; arm B `trxRuvs`, arm H `trxRuvFactors(..., "RUVs")`;
  the same `trxDaFit` and `trxDaApply` on the filtered counts; a call is FDR < 0.05. Data model: S3's, 5,000 genes, 2 groups of 6.
- **Margins:** (a) and (d): mean paired FDP difference H minus B at most +0.02 and mean paired TPR difference at least -0.02.
  (b): absolute mean paired difference at most 0.01 for FDP and TPR. (c): mean paired difference of the any-call share at most +0.01.
- **Stop trigger at zero (VAL-602 (1)):** any run in any cell where H refuses and B completes stops the check at once, goes to the
  coordinator and owner, and is not re-run or re-thresholded. Runs where B fails and H completes are counted and reported.
- **Intervals (reporting only, never a decision input):** paired t 95 percent intervals for mean paired FDP, TPR and any-call
  differences; Clopper-Pearson exact 95 percent bounds for single proportions (P1's share, any-call shares, refusal counts).
- **Seed rule.** Pilot: seed `9000 + i`, i = 1..20, the same seeds in every cell. Confirming: run i of cell c uses seed
  `s0 + 1000 c + i`, **s0 = 318000**, c = 1 (a), 2 (b), 3 (c), 4 (d), i = 1..500. B and H of one run share the seed and data.
- **Lifecycle (instrument check, before the pilot):** one run per cell through completion, then a planted failure (k = 99, which the
  current rule refuses with `trx_ruv_k_unavailable` and the earlier kernel cannot fit). Predictions: every cell gives status `ok` for both
  arms; B and H share k and the controls' digest; the planted run writes events for the arms that fail and still writes its table.
- **Pilot plan (not a decision; judges nothing):** 20 runs in each of the four cells (80 runs), one script per cell. The pilot's
  seconds per run give the projection for the 2,000 confirming runs: projected core-hours = 2,000 x (mean seconds per run) / 3,600,
  plus the per-job library setup; the projection plus 10 percent is committed in `spend.tsv` before any confirming request and must
  fit the 40 core-hour check budget (inclusive of lifecycle and pilot).
- **Budget:** section 6 is booked against the separate 40 core-hour check budget; the engineering ceiling (45, VAL-613) is not used by it.
- **Decision runs:** 500 per cell, NOT sent until the coordinator confirms that KIT-314 has landed with the kernels unchanged and gives the word.

## 6. Declared simulator check (GitHub runners only; frozen here, copied verbatim into `predictions.md`, committed before the lifecycle request)

**Purpose.** Measure the change in the legacy arm's calls (FDP, TPR) caused by moving W to upper-quartile counts. It does not decide whether the change ships (VAL-597 decided that); an unfavourable result stops the merge and goes to the owner (VAL-599, VAL-600), never re-run or weakened.

**Instrument (F03, VAL-600 (1)).** One script under `docs/qa/workflow-execution/kit/kit-318/`, on KIT-124 S3's data model (`docs/qa/workflow-execution/kit/kit-124/sim/s3_trx.R`; negative-binomial counts, 5,000 genes), run at the head build. Per run: `trxRuvGrid` once (`R/func_trx_ruv.R:16`) with the shipped automatic defaults, as `trxChooseRuv` calls it (`R/utils_workflow_trx_declarations.R:432-441`): `percentage_range = seq(5, 30, by = 5)` and `k_penalty_weight = 0.05` (`trxRuvGridParameters`, `:22-23`; the app's `trxNormGridParameters` passes the same), k = `grid$best$best_k`, controls = `grid$control_genes`; then two arms on identical inputs, sharing that grid's k and controls: **arm B** (the earlier rule, base's call) `trxRuvs(counts, log_cpm, design, grid$control_genes, k)` and **arm H** (the current rule) `trxRuvFactors(counts, log_cpm, design, grid$control_genes, k, "RUVs")`, each followed by the same `trxDaFit` and `trxDaApply` on the filtered counts. Both functions exist unchanged at base and head, so the pairing matches base against head exactly. T1 (the head step's W equals arm H) and T4 (the earlier rule equals arm B) tie the arms to the shipped step. P4 is therefore structural (shared grid) and kept as an assertion. A lifecycle request runs one run per cell through completion and through a planted failure before the pilot (AGENTS.md); one msrval journey per build is optional.

**Cell table (planted parameters; the centre is S3's C0: 2 groups of 6 runs, 20 percent of genes with an effect of 1 log2, one unwanted factor of strength 3; `s3_trx.R:38-48, :61-63`).**

| Cell | Depth per run | Effects | Unwanted factor | Role |
|---|---|---|---|---|
| (a) depth varied | log-uniform on [0.5, 2] (4x, as the synthetic trx_screen corpus, `tools/profiling/kit_omics_corpus.R:206, :234`) | 20 percent, 1 log2 | strength 3, uncorrelated with group | decision |
| (b) equal depth | 1 for every run | as (a) | as (a) | guard: change inert |
| (c) global null | as (a) | none | as (a) | guard: false calls |
| (d) confounded | as (a) | as (a) | strength 3, correlated 0.3 with group (S3's C5 rho) | decision |

**Scoring.** Per run: FDP (0 with no calls) and TPR at FDR < 0.05, for each arm. Per cell: the **mean of the paired difference H minus B** over the runs on which both arms complete; the decision reads the **point estimate**. **Intervals (reporting only; VAL-602 (2), F19):** paired t 95 percent intervals for the mean paired FDP, TPR and any-call differences, over the runs on which both arms complete (called "95 percent intervals", not "exact"); Clopper-Pearson exact 95 percent bounds for single proportions (P1's share, each arm's any-call share in (c), refusal counts per arm), as in M24 and M27. A run where the current rule (H) refuses and the earlier (B) completes is scored as **its own outcome**, counted and listed per cell, not averaged into the mean; a run where B fails and H completes is **counted and reported** per cell, also outside the mean (VAL-602 (1)). Global-null measure in (c): the share of runs with any call at FDR < 0.05, paired difference H minus B. P1 aggregation: the share of runs with |r_H| < |r_B| (r = correlation of W_1 with log library size) and the median |r_H|.

**Prediction and margins (VAL-600 (2); superseding VAL-599 (2)).**
- P1 (mechanism): in (a) and (d), the share of runs with |r_H| < |r_B| is at least 0.9 and the median |r_H| is below 0.5 (T2's bound).
- P2 (decision cells (a), (d)): mean paired FDP difference at most +0.02 and mean paired TPR difference at least -0.02. Direction expected (equal or lower FDP, equal or higher TPR) is stated as expectation only; the opposite sign within the margin is a pass.
- P3 (guards): in (b), absolute mean paired difference at most 0.01 for FDP and for TPR (two-sided: the change should be inert); in (c), mean paired difference of the share of runs with any call at most +0.01 (one-sided: fewer false calls is not a failure).
- P4 (structural): k and controls identical in every run (shared grid); a difference is an instrument fault.
- P5 (refusals, VAL-602 (1)): **zero** runs in any cell in which the current rule refuses and the earlier completes. None of the refusals of section 4 is reachable by design on these cells (residual limit 12 - 2 - 1 = 9 against k at most 3; at least 10 controls; an upper quartile of 0 would need three quarters of the kept genes at 0 in one run; identical runs cannot occur), so one is a degenerate fit and is worth stopping for.

**Budget (F05).** A 20-run pilot per cell (seeds 9001-9020 as KIT-124; instrumentation and cost only, it judges nothing), projection committed before the confirming request; then 500 runs per cell, confirming seeds by a fixed rule: run i of cell c uses seed `s0 + 1000 c + i`, with `s0` fixed in `predictions.md` before the request (cells use disjoint ranges; B and H of one run share the seed and the data, F20); ceiling **40 core-hours** in total, inclusive of the lifecycle request, the pilot and any instrument re-send. (For scale: S3 with about 14 arms and 14,500 runs cost 70 to 135 core-hours, `tickets/kit/KIT-124.md:73, :173`; this is two kernels on four cells.) Attempts: one planned confirming request; mechanics failures with no result under VAL-54 (VAL-537 waives the cap), each recorded; a valid result keeps the one-correction rule and an unfavourable valid result is never re-run.

**Stop rule (frozen).** P4 fails: instrument fault, fix and re-send under VAL-54. P2 missed in the unfavourable direction in (a) or (d), or P3 missed: stop, do not merge, report to the owner with the cell numbers; **P5 missed (any run where H refuses and B completes): stop at once and go to the coordinator and owner (VAL-602 (1))**; the change is not weakened, not re-run, not given another threshold. P1 missed while P2, P3 and P5 hold: report; the change may merge and the change report says the mechanism was not confirmed. Ceiling reached before the confirming run completes: stop and return to the coordinator.

**Outputs.** Per cell, base arm and head arm: mean FDP, mean TPR, W_1 correlation, runs, refusals, paired differences with the intervals of the Scoring paragraph; runs where B fails and H completes; committed to the ticket's evidence location; the ledger row states predicted against observed.

## Addendum 1 (2026-12-05; VAL-619, implementation audit I01, I02, I03), committed before the decision request

Changes nothing in section 6 above: no margin, cell, n, seed rule or stop rule moves. It fixes what the instrument and the summary do.

- **Script.** `sim/k318_paired.R` after the VAL-619 edit, sha256 `f54ee3683fee9e19bb32f2a4adc6aa249476b03bf1c5986c864ce7397b91d52e`
  (the `run` mode is unchanged from the pilot; only `summary` changed). Its lifecycle script `sim/k318_summary_lifecycle.R`
  (sha256 `9f7547b8fd3afdfcc2a0667016a6442fc5d0bc58b457446cd264328af9af7506`) passed on the runner (run 47501128310): clean folder; pilot and lifecycle files in
  the folder ignored; H-only crash flagged (P5 STOP, from the runs and the events); duplicate seeds refused; a short cell refused.
- **VAL-619** (coordinator, under VAL-537, provisional with VAL-600 and VAL-602): P5 counts every run in which H's status is not `ok` while
  B's is `ok` (classed refusal or crash), read from the runs files and the events files; the summary reads only decision-run files
  (`paired-runs-confirm-*.tsv` and `paired-events-confirm-*.tsv`; never pilot or lifecycle files); it refuses unless each of the four cells
  holds exactly 500 distinct seeds in one B row and one H row per seed (duplicates are refused, not double-counted). The outcome reports,
  per cell, h_refused_b_ok, h_crashed_b_ok, b_failed_h_ok and both_failed, the files summarised and the seed count.
- **Layout.** 8 jobs of 250 runs (per cell, runs 1-250 and 251-500; `run <out> confirm <first> <last> 4 <cell> 318000`), one request each.
  Each job's confirm files are committed into one folder and a single summary request runs `summary` over that folder.
- **500-seed rule.** Run i of cell c uses seed 318000 + 1000 c + i, i = 1..500 (c = 1..4 for a..d); the summary requires them all.
- **Forecast (I03), dated 2026-12-05, before any decision result, information only:** (b) the pilot's paired TPR difference was -0.0115 with a
  95 % t interval of (-0.0186, -0.0044), a real small effect, so a P3 stop is roughly as likely as not; (c) the +0.01 margin is about half its
  standard error at n = 500. A stop goes to the owner with the paired intervals and this note; nothing is re-thresholded or re-run.
- **Correction of wording in `outcome.md`:** "at n = 20 both are inside their intervals' noise" held for the margin breach, not for the effect;
  see the corrected sentence and the forecast section in `outcome.md`.
- **Projection (spend.tsv row):** 8 jobs, about 21 min each, 11.2 core-h, plus 10 percent = 12.3 core-h, booked to the 40 core-hour check budget
  (5.30 used including this lifecycle re-send).

## Note after the frozen text (2026-12-05; not part of it)

The decision runs were sent before KIT-314 landed. The result audit checked that every function the simulation calls is unchanged on kit-314's head and on staging, so the numbers hold for the merged head. Ledger VAL-627 (staging a20f9a16) records this and also corrects VAL-624.

# KIT-314 Part C: simulator scripts and lifecycle predictions (committed before any request)

Scripts: `sim/k314_common.R`, `sim/k314_s1.R`, `sim/k314_s2.R`, `sim/k314_s3.R`, `sim/k314_lifecycle.R`. S4 follows the lipid/metab
wiring. The KIT-313 harness (`k313_common.R`, `s1_classic.R`, `s2_limpa.R`, `s3_trx.R`) is read from
`docs/qa/workflow-execution/kit/kit-313/sim/` (K314_BASE_DIR) and never edited: each run copy applies anchored text edits (an anchor
not found exactly once stops the run; `K314_DRYRUN=1` applies them and parses the result). Nothing here was run: the edits were
applied and parsed against the KIT-313 files read with `git show origin/kit-313:<path>` (S1 15 edits, S2 14, S3 13) and the five
scripts and `R/` parse. Run on the merged head only (KIT-313 head A, KIT-312, KIT-315 are not on this branch yet).

## What the scripts do (ticket 5.2)
- Cells and seed indexes as the ticket: B0 30, BP25 32, BP50 33, BU 34, BC 35, BM 36, BN 37, BA 38, C0-k314 39, C3-k314 40,
  C4-k314 41, S8-k314 42; B1 = the base cell S8 on its own seeds (index 15 in S1 and S3, **18 in S2**, where the base table numbers
  S1..S14 as 11..24); 31 unused. Seed = 100000 + 10000 x index + run; arm stream = seed x 100 + arm; the flips of BP use stream
  seed x 100 + 90 with the random state restored.
- Arms per declaration cell: 1, 2 (informational), 7, 51, 52, and 17 on the cells whose generator has a true batch (S8, BP25, BP50,
  BU, BC, BM, S8-k314). BN and BA run no arm: every seed's declaration is asserted `aliased` (k314-declarations-<s>.tsv).
- Declared labels: `true` (S8, BU, BC, BM, S8-k314), `decoy` (B0 and the controls: each group split into two halves, a balanced
  crossing layout), `flip` (BP25, BP50: exactly ceiling(p n) labels replaced by a different level), `nested` (BN), `aliased` (BA).
- Generators: BC is S8's layout with 5 : 1 (control 5 in batch 1, treated 1); BM is six batches of two, one sample of each group,
  one standardised indicator per batch contrast (5 columns), each with S8's step distribution (a declared generator change); BU is
  the S8 cell with rho 0.3 (S1, S2) or with a second factor of rho 0.3 orthogonal to group and batch (S3, whose S8 has no separate
  factor); B0 is C0's generator with the decoy declaration and no batch effect.
- Arm 51 and arm 52 go through the package (never the harness test with a renamed column): S1 `declareProtRuvNoFactors` +
  `resolveProtRuvModelInput` + `runProtRuvModelContrasts(batch_column = "batch", exact = FALSE)` and `computeProtRuvModelFactors(
  ruv_batch_column = "batch")` + `protRuvBatchModel` + the kernel (`exact = TRUE`); S2 `differentialAbundanceAnalysis` on a state that
  declares the batch and `diaRuvCovariatesByRuleKernel` (design `groups_all_features_batch`); S3 `assertProtRuvBatchEstimable`,
  `trxDaFormula(.., "batch")`, `trxDaFit`/`trxDaApply`, `trxRuvFactors(batch_column = "batch")`. With E = 0 arm 52 returns arm 51's
  result. Column `k` = number of W factors (0 for arm 51; S3's arm 17 reports 1, the batch term, as in the base).
- Refusals: the package's classes (`prot_ruv_batch_not_estimable`, `ruv_k_above_limit`, `prot_ruv_factors_unavailable`,
  `omics_ruv_no_residual_df`, `trx_ruv_k_unavailable`) and the harness's own (k = E above n - rank([groups, batch]) - 1 for arms 7
  and 52, class `k314_refusal`) give status `refused`, scored as arm 1's result for that seed, counted, not redrawn.
- Extra columns: `decl_class`, `decl_levels`, `decl_residual_df`, `mislabelled`, `k_limit` (every row), `w_batch_cancor` (arm 52: the
  largest canonical correlation of W with the declared-batch indicators), `direct_diff` (lifecycle only).

## Lifecycle (one invocation per simulator, 5 runs, seeds 9001-9005; no pilot or counted run is sent before it passes)
Cells S8 (B1), BP25 and BN; arms 1, 2, 7, 17, 51, 52; then S8 with `K314_FORCE_FAIL=52:9003`; then an unknown cell.
Predictions (each a check row; a failing row is an instrument finding, recorded, not hidden):
1. Completion: exit 0, the meta file says finished, no row crashed, arms 51 and 52 present with a status for every run of S8 and BP25.
2. BP25 mislabelled = 3 on every row (ceiling(0.25 x 12)); S8 mislabelled = 0; BN returns `aliased` for all 5 seeds with no arm row.
3. Arm 51 equals a direct package call within 1e-12 (S1: the whole DA route `differentialAbundanceAnalysis`; S2: the carrier
   kernel's declared state; S3: arm 51 is the direct call).
4. B1: arm 51 equals arm 17 row by row on the S8 seeds: **tolerance 0 in S1 and S3, 1e-12 in S2** (the ticket's R3-04). Stated
   risk, not an expectation of failure to be tuned away: in S1 arm 17 is the harness's `runTestsContrasts` while the package's
   no-factor route (`runProtRuvModelContrasts`, `exact = FALSE`) applies the TREAT moderation of the kernel (trend and robust, M30)
   that `runTestsContrasts` omits; if the p-values differ for that reason the measure differences will be small but non-zero, the
   check fails at tolerance 0, and the finding goes to the coordinator (arm 17 through the same kernel, or a stated tolerance, is a
   decision; no threshold is changed here). S3 and S2 take the same call in both arms, so they are expected to pass.
5. Forced failure: exit 0, the run finished, arm 52 of run 9003 is `crashed`, no other row is, the message `forced failure` is in the
   log (s1-runs.log, s2-errors.tsv, s3-events.tsv).
6. Unknown cell: non-zero exit status and `unknown cell` in the output.
Cost (derived from the per-cell-seed figures of ticket 6, 0.0062 to 0.0090 core-h, plus the load per invocation): under 0.3 core-h
of simulation per script and about the job's fixed set-up; the three scripts together are inside the 350 core-h ceiling's
lifecycle allowance and far below the 17.3 core-h engineering headroom.

## Pre-run decisions (coordinator, before any result)
- **S1 arm 17.** In S1 arm 17 uses the package's no-factor kernel, `runProtRuvModelContrasts` with `exact = FALSE`, TREAT trend and robust
  (M30) and the per-feature rule, on the true batch, in place of the harness's `runTestsContrasts`. Reason: `runTestsContrasts` omits the
  TREAT moderation of M30, so comparing it with arm 51 would compare two moderation settings, not test that the package wires the batch
  term as the true-batch model does. The tolerance stays 0 in S1 and S3, 1e-12 in S2. Arm 17 is not used in the decision table. This
  replaces the stated risk in prediction 4 above: arm 51 is expected to equal arm 17 exactly in S1.
- **B1 seed index in S2.** B1 runs on S8's own seeds: index 15 in S1 and S3, **18 in S2**. The ticket text says 15 for every script; the
  coordinator will have the ticket corrected.

## For the owner
No new user-facing string in these scripts. Not covered here: S4 (package-route arms need the lipid/metab wiring), the pilot
(seeds 9001-9020) and its projection against the 350 core-h ceiling, which follow the lifecycle.

## Order change (coordinator, 2026-12-05) and the lifecycle requests
Lifecycle and pilot run now on the kit-314 head (85f528d1 plus the runner wrapper commit), in parallel with the lipid/metab wiring, not after KIT-313.
They are not counted evidence. The pilot therefore runs on a head without KIT-313. The arms run are 1, 2, 7, 17, 51, 52; none of them is a KIT-313 first-pass
(`first_pass_nulls`) arm (31-34, 41-43), so no arm here reads the KIT-313 limits or first-pass code; arms 7 and 52 (all-features RUV) are the ones a
KIT-313 head could touch, through the limits table (empty at head A) and the check bound. The counted runs bind to the head that carries KIT-313.
`sim/k314_ci.R` (new, runner entry) writes the KIT-313 harness files from `origin/kit-313` (fetch_refs) to a scratch directory and sets K314_BASE_DIR; it
changes nothing else. Three requests, one per simulator (S1, S2, S3 run in parallel), script `k314_lifecycle.R <s> out 4`; predictions as in the
Lifecycle section above (all six check rows pass). Then the pilot (seeds 9001-9020, one request per simulator) only after the lifecycle checks are read.

## Lifecycle result (runs 47433515751 S1, 47433519812 S2, 47433524520 S3, head 9ef6e377) and the pilot request
All check rows passed in all three: completion, the forced failure observed through to the end (arm 52 of run 9003 crashed, no other row), the unknown cell (exit 1),
BN `aliased` for every seed, B1 arm 51 equals arm 17 (largest difference 0 in S1, S2 and S3), arm 51 equals the direct package call (difference 0). The lifecycle
is passed; no instrument defect.

Pilot (not counted evidence; head carries no KIT-313, see above): one request per simulator, `k314_<s>.R` through `k314_ci.R`, 20 runs per cell (seeds 9001-9020),
cells S8 (= B1), B0, BP25, BP50, BU, BC, BM, BN, BA, C0-k314, C3-k314, C4-k314 and S8-k314, arms 1, 2, 7, 17, 51, 52 (17 only where the generator has a true batch),
4 cores. Predictions: exit 0 and the run finished; no crashed row; arm 51 and 52 present with a status on every declaration and control cell; BN and BA
`aliased` for all 20 seeds with no arm row; B1 arm 51 equals arm 17 on the S8 seeds (tolerance 0 in S1 and S3, 1e-12 in S2); BP25 mislabelled 3, BP50 6 on every row;
`refused` rows only where the rule or the k limit refuses (counted, not redrawn). Cost: per cell-seed 0.0062-0.0090 core-h (ticket 6), so about 260 cell-seeds
per simulator, about 2 core-h each, 6 core-h for the three; the projection against the 350 core-h ceiling is computed from the measured seconds per cell in the
meta files and committed before any counted request.

## Decision on BM (coordinator, 2026-12-05) and S4 (written before any S4 request)
BM is kept as specified; no change to the declared workload to obtain an informative result. Its arm 7 and arm 52 refusals (k = E above n - rank([groups, batch]) - 1 = 4) are scored by the
R3-02 rule (as arm 1, counted, not redrawn) and reported as they fall, with the refusal rate per simulator. Pilot (seeds 9001-9020): S1 20 of 20, S2 2 of 20, S3 0 of 20. **BM in S1 says nothing about
arms 7 and 52**: every S1 BM seed is a refusal for them.

**Corrected 2026-12-05 (VAL-590, owner).** The paragraph above is superseded for arm 7. Arm 7 carries no batch term, so the extended k limit never applied to it: its pilot refusals (S1 20 of 20, S2 2 of 20) were a simulator artifact, void, and arm 7 now runs as the package runs it, with its own k, and is never scored as arm 1 because of the batch limit. Only arm 52's refusals (k = E above 4 in BM) stand and are scored as arm 1 under the frozen R3-02 rule, counted, reported and never redrawn; BM in S1 is read as the cost of arm 52's refusal, not as a comparison. The refusal rate per cell and arm is written to `<sim>-refusal-rates.tsv` beside every outcome; the class rule is unchanged. Ticket 5.2's sentence is corrected to match.

S4 (`sim/k314_s4.R`, 18 anchored edits of the KIT-313 s4_lipid_metab.R, parse-checked by `K314_DRYRUN=1`; nothing run): cells B0, BP25, BP50, BU, BC, BM, C0-k314, C3-k314, C4-k314, S8-k314 at the
common seed indexes (S8 = B1 at index 15), BN and BA asserted `aliased` per seed. Generator changes, declared: `first_a` (BC: 5 controls and 1 treated sample in the first batch), `batches` (BM: six
batches of two, one sample of each group, five standardised indicator contrasts each drawn as S8's step, no batch step on the QC injections), BU = the base "three" cell (drift, step, an undeclared
factor of rho 0.3), B0 and the controls = the base C0, C3 (no unwanted variation), C4 (no effects) with the decoy declaration. Arms 1, 2, 7, 17, 51, 52 (17 where there is a true batch).
Arm 51: `runLipidsDA(ruv_factors = )` on the record the package's batch_in_model step builds (status none, `ruv_batch_column = "batch"`); arm 52: `runOmicsRuvFactors("groups_all_features", k = E,
"user", ruv_batch_column = "batch")` per assay, then `runLipidsDA`; refusals (extended k limit, the package's classes) are scored as arm 1 per assay. Only the lipid class is simulated, as the base
script does (the start-up check proves lipid and metab identical); in the lifecycle (K314_LIFECYCLE) arm 51 also runs `runMetabolitesDA` on the same records and `direct_diff` is the largest p-value
difference (the metab cross-check, tolerance 1e-12). B1: arm 51 equals arm 17 (daKernel `~ 0 + group + batch`) within 1e-12 (two routes into the same limma kernel; stated, not tuned).
Lifecycle predictions as S1-S3: all rows pass (completion, forced failure 52:9003 crashed with its message in s4-notes.tsv and no other row crashed, unknown cell exits 1, BN aliased 5 of 5, B1
51 = 17 within 1e-12, arm 51 metab difference within 1e-12, BP25 mislabelled 3). S4 per-cell-seed cost is unknown (base all-arm rate is the highest of the four); the pilot measures it.

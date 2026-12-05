# KIT-313 5.1 / 5.4: public harness (freeze candidate addition F6; text only, nothing sent)

To be folded into `predictions-freeze-candidate.md` (branch kit-313-validation) by the coordinator. Branch `kit-313-public`,
built from `origin/kit-295` 664466f09; the run tree is head A (7815b1edc) `R/` and `tests/` (diff empty) with the kit-295 harness,
the kit-160..168 preparations and these changes. Scorer files are not touched.

## F6.1 Scorer pins (kit-295 branch blobs at 664466f09; file `scorer-pins.sha256`; paths relative to `kit-295/`)
`scorer/predictions.md` and `scorer/runs.tsv` (records, not scorer code) are not pinned; all other tracked files under `scorer/` are.

| file | sha256 |
|---|---|
| `scorer/plan-format.md` | `53f59bdaffc6cb464d5178f92a50ed67ce5c07dcc0b0388395705f31f8b5a259` |
| `scorer/run-scorer-tests.R` | `ef5519cf5b5eacee3d75c2b908db237785b631ea8f11a114a67cf67d137c17d9` |
| `scorer/scorer-cell.R` | `e29a0bfe73197e3516c3bf69247e361787a5852a8d1edf70975ce7a8a3c6569b` |
| `scorer/scorer-lib.R` | `e172ef8c0e6bfc98bbe13a8da28460fc86a86817f6ee95e7849301e358b27bab` |
| `scorer/scorer-run.R` | `26001244b521f6c2220c1e13972cbe8d954bfea7eb6ac92ce1597443d68c2769` |
| `scorer/scorer-set.R` | `83729a366b69c9f01cbff5ab5c5d3e9b87d14527f081cef822e5feffb2ed246d` |
| `scorer/tests/test-scorer-cell.R` | `a978cfbb85673ca56793670a10dc2ac2434c12655a71ab06435c9e16cc8f37e3` |
| `scorer/tests/test-scorer-measures.R` | `902f8aeacf6e5bc6dd2513c79684ab6b7ed8227176959d109a90cfea1e304758` |
| `scorer/tests/test-scorer-pca.R` | `ab47add25799f75495161f3ebc4a76b689059b0f7489514b25b82e2d50c60b83` |
| `scorer/tests/test-scorer-round2.R` | `0d16d49735836d4759a97291b0093d8aa0777de43178fbbba326ad1e08253f93` |
| `scorer/tests/test-scorer-round3.R` | `42ed286f0710af6a276356f2e234924bd075ca729e52986578fe0a0ec6b5aaab` |
| `scorer/tests/test-scorer-truth.R` | `a7edb2f7201403bec67a0b2cbfa69452044a7c893df2a071a7a690b0bc141a4f` |

Added to the pin list (audit P-04, P-05), paths relative to `kit-295/`, sha256 of the files at the run commit (the msrval files equal head A's):

| file | sha256 |
|---|---|
| `../kit-159/harness/msrval/R/arms.R` | `926ea7dd901c3d3f5cf1af2a771ee33ba407f2316d14204618ef5a264cb38053` |
| `../kit-159/harness/msrval/R/driver.R` | `3f6a9da03ffcba9a68e909151fa4a337645320bbe3d0e887360a632ebb64286d` |
| `../kit-159/harness/msrval/R/scripts.R` | `3c3980dd6284393583daf40b791cb80dabf3bbcd0086771093c6c70729cb0b54` |
| `plan-writer.R` | `fb40e559ff8fe78b520b5dbc301d9789234c4627c8195046e76995ead0e76ebd` |
| `plan-config.tsv` | `81ab124e32520000299da3fe40eb6024b4f7b1f767f3c623ea5ee0c2fba93f3f` |
| `tests/test-k295-pure.R` | `b5d93e34b2428d46209a0dcd03de4b809c9586918cae5140be624a4a2ef5d243` |

On-runner check: `k313CheckScorerPins()` (`kit-295/k295-lib.R`), called at the start of `counted.R` and `score-job.R`; it writes
`scorer-pins.tsv` (file, sha256, status) into each script's output folder and stops with class `k313_scorer_pin` when a pinned
file is missing or differs, or the pin list is absent or malformed.

## F6.2 Declared harness changes (5.1: nothing else)
- Option ids `first_pass_nulls_s075`, `_s050`, `_s025`, `_s010`: the design `first_pass_nulls` (arm built by
  `msrval::valArmRuvDesign("first_pass_nulls")`, id renamed) with the share carried by the arm and applied for the cell's run by
  `k313WithFirstPassShare` (replaces `ruvFirstPassDefaults` in the package namespace for the run, restored on exit; no panel
  input holds the share at head A, the request step reads it from that table; R/ is not changed). Floor stays the table's 0.
- Option id `first_pass_nulls_legacy`: the same arm with options `MultiScholaR.ruv_first_pass_controls = "drop_top_25"` and
  `MultiScholaR.ruv_first_pass_estimator = "ruvg"` (the earlier replay markers: share 0.75, each omic's earlier rounding, RUVg in
  transcriptomics, no check) and no share.
- All five ids read like `first_pass_nulls` in `k295CellRuv`, `k295WantsWFromDesign` and the plan's option class (`w_in_model`).
- Route readers: `k295TrxRuv`, `k295ProtRuv` and `k295FactorsPerAssay` add `ruv_check`, the step record's share, floor, estimator,
  variant and joint-check fields (`K313_CHECK_FIELDS`); NULL under any other design or the earlier rule.
- Sidecar `ruv-check.json` (at most 2 KB) in the cell's record folder, first-pass cells only: the readers' fields and the analysis
  record's copy by step (the copy is dropped, then all but share and outcome, when over 2 KB).
- `counted.R` and `score-job.R`: one line each, the pin check.
- The msrval files `arms.R`, `driver.R` and `scripts.R` differ from the counted 0.9.1 ones by KIT-312's `design_overrides` (the supplied arm's list moves into
  it; every route's design step calls `api$design_overrides()`, which returns early when the list is empty): a no-op for arms without a supplied list, as all
  cells of the public run are. They equal head A's msrval and are pinned (F6.1).
- Scope of the share swap: `k313WithFirstPassShare` replaces `ruvFirstPassDefaults` in the harness's own process, where every step runs in process (no worker).
  In the application the worker evaluates `ruvFirstPassDefaults()` in its own process, so the swap would not reach a managed worker; the harness uses none.

## F6.3 One-unit lifecycle request (prepared, NOT sent): `request-drafts/k313pub-lifecycle-quartet-batch-aa4730df.json`
Package commit aa4730df (run tree: R/ and tests/ equal head A). Projected about 25 min, about 1.7 core-h. Options run legacy first. Decision: PASS on every check = the public harness may go to its freeze candidate; FAIL from test mechanics with no result = fix and re-send under VAL-537, recorded; FAIL from a valid result = reported to the coordinator, never re-run, never weakened. The runner CPU model is recorded by run-tests in scripts/cpu.txt. Unit `qbatch-R_ILM_L1_B1` of `quartet_batch`, options s075, s050,
s025, s010, legacy and none (`counted.R`), then the scorer job (`score-job.R`), then the checker `lifecycle-check.R` (one script, replaces
the by-hand reading). Checks, each with a PASS/FAIL verdict: cell present; per share cell the control count equals the expected keep count
(`ruvFirstPassKeepCount`, transcriptomics rounding) for the tested genes; check fields present and `ruv-check.json` present; check fields
absent in the legacy cell; no refusal in any cell; legacy metrics equal the 0.9.1 counted unit's metrics exactly, per metric (seconds
excluded), likewise `none`; `pre_ruv` equals the counted one; scorer pins all ok; reference hashes recorded. Reference: `reference-091/`
(from origin/kit-317-baseline-091, run 47175255274, package commit 9df15aeb5; hashes in `reference-sources.tsv`). A failure is an instrument
failure (VAL-54/VAL-537, max three).

## F6.4 Fetch layer and divergences
- The run tree is head A with the kit-295 harness overlaid (kit-295's `R/` is older). The KIT-317 fetch-once cache and transport fallback
  are carried in (`k295-lib.R` and `kit-317/` equal origin/kit-317-harness 091045462; `counted.R` is kit-295's plus three lines (cache source, cache status, pin check), not 091045462's counted.R; scorer untouched); `git diff 7815b1edc <run
  commit> -- R tests DESCRIPTION NAMESPACE src inst` is empty. The cache key `k317-inputs-v1-2f90d8d2...` exists. ExFold/seqc paths in
  `counted.R` still use `k295Download` (not relevant to quartet).
- Pins: `predictions.md` and `runs.tsv` are records and stay out of the pin list.
- Proteomics gap: share recorded, control count not observable on the classic proteomics route (RUV is not applied on the classic fixture,
  the saved value holds no control set; `ruv_applied` FALSE). The recorded share (0.5 and 0.75) is asserted; the control-set assertions run
  only where RUV was applied.

## F6.5 Fixture tests (run-tests, GitHub runners)
- Public-harness head aa4730df, run 47493964170: 8 of 8 tests pass, but K313-6's control-set assertions did not execute (`ruv_applied` FALSE on the classic
  fixture): there the proteomics share is evidenced by the recorded share (0.5, 0.75) only. K313-6 took the one correction pass and two VAL-537 instrument re-sends
  (no result: the assertion read a field that is not a control count). Fail-first base 47488927102: 7 of 7 error.
- Freeze pass (audit P-03..P-08), fail-first pair: base 47500524105 (previous checker and pins, new tests) fails K313-4 (1 expectation) and K313-8 (3 failed, 1 error);
  head 39a84f88, run 47500526155: 9 of 9 tests pass (171, 9, 16, 9, 22, 5, 14, 3, 22 expectations). K313-9 is a test of existing behaviour (no code change), so it
  passes on the base as well.
- P-03, K313-9: RUV applied with k typed as 1 (inputs `ruv_k_rule` = user, `ruv_k_user` = 1), shares 0.5 and 0.75. Classic proteomics (`prot_lfq`): 200 and 300 controls
  of 400 proteins, equal to `ruvFirstPassKeepCount(400, share, 0, "ceiling")`. DIA with limpa (`prot_dia_limpa`): 197 and 295 of 393, equal to the same function at 393
  tested proteins (ceiling(0.5 * 393) = 197, ceiling(0.75 * 393) = 295). The tested count is not observable; the check requires one tested count that explains both
  counts, and it is the complete case (all proteins tested) on both routes. This is on the package's synthetic fixtures; no public proteomics unit has run.
- Spend 11.08 core-h cumulative against the 5.4 ceiling of 75 (booked in `spend.tsv`). Decisions are recorded in `runs.tsv`.

## F6.6 Lifecycle result (run 47498038497, package aa4730df, 24.0 min, 1.60 core-h)
PASS 37, FAIL 0. Control counts at shares 0.75, 0.5, 0.25, 0.1: 19626, 13084, 6542, 2616 of 26169 tested genes, each equal to the expected count. Legacy cell:
125 of 125 metrics exactly equal to the 0.9.1 counted unit. Pre-RUV state equal in all six cells; scorer pins ok; no refusal; check fields and sidecar present
in the share cells and absent in the legacy cell. `none` is the reused reference cell, so its comparison is trivially equal. Runner CPU AMD EPYC 7763, the
reference's CPU. Files: `lifecycle-result-47498038497/`. Cumulative spend 6.89 core-h.

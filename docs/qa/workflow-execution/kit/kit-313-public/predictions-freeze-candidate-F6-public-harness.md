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
  only where RUV was applied. K313-9 runs that control-set check with k typed as 1 on the classic and limpa fixtures (F6.5).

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
in the share cells and absent in the legacy cell. `none` was re-run by `counted.R` (own record, 119 metric rows) and 118 of 118 of its metrics equal the counted cell's (the evidence for reusing `none` on transcriptomics units). Runner CPU AMD EPYC 7763, the
reference's CPU. Files: `lifecycle-result-47498038497/`. Cumulative spend 6.89 core-h.

## F6.7 Run commit of every 5.4 request (audit FZ-01)
Every 5.4 request names `39a84f881812c056b9f170dfbf61221d0b0b02c2` (or a docs-only descendant on `kit-313-public`) as both `package_commit` and `tools_ref`.
`git diff aa4730df 39a84f881` touches only `lifecycle-check-lib.R`, `lifecycle-check.R`, `test-k313-public.R`, `scorer-pins.sha256` and records; `counted.R`, `score-job.R`,
`k295-cell.R`, `k295-lib.R`, msrval, the scorer and `R tests DESCRIPTION NAMESPACE src inst` are unchanged. The six added pin lines are gates (they can stop a run, not change a
value), so the lifecycle at aa4730df transfers to 39a84f881 for every counted metric. Each request's `meta.txt` must show this `package_commit`.

## F6.8 Declared record-only check for the proteomics share cells (audit FZ-02; no run, tests untouched)
For every RUV-applied proteomics share cell of the public run (p15 DIA, p15 limpa, TMT), read from the cell's own record: some tested count T with
`T <= control_set_features` and `ruvFirstPassKeepCount(T, s, 0, "ceiling") = control_set_n` must hold for all four shares (0.75, 0.5, 0.25, 0.1) of the unit at once.
The reading reports the band of such T (complete case T = `control_set_features`), and requires the legacy cell's `control_set_n` to equal the s075 cell's. FAIL means the
mechanism failed (an instrument failure, VAL-54/VAL-537). A cell where RUV was not applied (`ruv_applied` not TRUE, k = 0) is reported as "RUV not applied", never counted as a pass.
This reading costs no compute; it is done on the results of the request, before the results are used.

## F6.9 Reuse rule (iii): the 45 files of `git diff 78c4c7ba..39a84f881 -- R/` and their reach (audit FZ-03)
The run tree's `R/` equals head A's, so the diff to the counted package's `R/` (78c4c7ba equals 9df15aeb5 in `R/`) is the diff to head A. 45 files, 1872 insertions, 276 deletions
(KIT-312, KIT-313, KIT-315). Each hunk was read (no run) against the question: can it change a metric of the `none` or the `groups_all_features` cell of a public unit?

| file | +/- lines | reach into none and groups_all_features | reason |
|---|---|---|---|
| `R/func_general_ruv_factor_count.R` | +197 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; `RUV_CONTROL_RULES` gains a value; the replay check reads `protected_features` only when present |
| `R/func_lipid_qc.R` | +7 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; `as.vector(keep_rows)` is the identity on a logical |
| `R/func_lipid_s4_normalization_methods.R` | +6 -1 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_metab_qc_filtering_helpers.R` | +8 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; `as.vector(keep_rows)` identity |
| `R/func_metab_s4_qc_methods.R` | +6 -1 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_omics_ruv_factors.R` | +25 -14 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged; the new refusal fires only when a share is given with another design |
| `R/func_prot_norm_optimization_helpers.R` | +55 -8 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged (`protRuvFirstPassControls`); `dropProtSuppliedControls` and `dropLimpaSuppliedControls` run only for a supplied list |
| `R/func_prot_qc_filtering_helpers.R` | +51 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_prot_qc_peptide_group_filters.R` | +28 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_prot_qc_peptide_methods.R` | +6 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_prot_qc_peptide_technical_replicate_filters.R` | +17 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_prot_s4_qc_filter_methods.R` | +12 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/func_ruv_first_pass.R` | +418 -0 | no reach | new file: the share table, rank rule, request, joint check and record fields; called only for first_pass_nulls (`ruvFirstPassRequest` returns every other request as it came) |
| `R/func_trx_filter.R` | +12 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list (`protected = character()` default) |
| `R/func_trx_ruv.R` | +14 -8 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged (`trxRuvDesignControls` first-pass branch; the all-features branch is untouched) |
| `R/mod_omic_da.R` | +6 -2 | no reach | text of the association lines; adds the joint-check line only where the check outcome is warning or refusal |
| `R/mod_omic_design.R` | +53 -5 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list (the design tab box for the control list; empty box = no list) |
| `R/mod_omic_norm.R` | +39 -3 | cannot rule out (lipidomics, metabolomics) | KIT-315 (VAL-561) entry of lipidomics and metabolomics: the panel gate default, the single Skip entry, `omicNormRuvInput`, `omicNormEffectiveRuvMode`; the cells set the gate option explicitly so the same branch should run, but a change of the entry path cannot be ruled out by reading |
| `R/mod_omic_norm_panels.R` | +143 -22 | cannot rule out (lipidomics, metabolomics) | KIT-315 (VAL-561) entry of lipidomics and metabolomics: the panel gate default, the single Skip entry, `omicNormRuvInput`, `omicNormEffectiveRuvMode`; the cells set the gate option explicitly so the same branch should run, but a change of the entry path cannot be ruled out by reading; the rest of the file is text and the read-only list box |
| `R/mod_omic_qc_tabs.R` | +2 -1 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_design_builder_helpers.R` | +5 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_design_import_helpers.R` | +1 -1 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_norm_workflow_helpers.R` | +2 -2 | no reach | `omicNormRuvInput` wraps the input: it adds the list only when one is entered; the choice is read as before |
| `R/mod_prot_qc_peptide_intensity.R` | +3 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_qc_peptide_replicate.R` | +2 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_qc_protein_intensity.R` | +4 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_prot_qc_protein_replicate.R` | +2 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/mod_trx_qc_filter.R` | +2 -2 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_omic_gui_config.R` | +88 -26 | cannot rule out (lipidomics, metabolomics) | KIT-315 (VAL-561) entry of lipidomics and metabolomics: the panel gate default, the single Skip entry, `omicNormRuvInput`, `omicNormEffectiveRuvMode`; the cells set the gate option explicitly so the same branch should run, but a change of the entry path cannot be ruled out by reading; first-pass wording and the trx method name are text |
| `R/utils_workflow_analysis_record.R` | +63 -9 | no reach | record, replay marker or text only: no value of a metric or a table changes (records, summary text, replay markers) |
| `R/utils_workflow_dia_products.R` | +102 -18 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged and supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; two unconditional lines checked: the re-indented clean-up sets an absent protected list to NULL (no-op), the new `fixed` markers are record fields |
| `R/utils_workflow_dia_qc_rollup.R` | +49 -17 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_workflow_dia_sessions.R` | +3 -2 | no reach | saves and restores the control list field; absent without a list |
| `R/utils_workflow_dia_state.R` | +2 -1 | no reach | keeps `protected_features` in provenance values; absent without a list |
| `R/utils_workflow_execution.R` | +28 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list (parameter validation accepts an absent list); `ruvFirstPassRequest` returns non-first-pass requests unchanged |
| `R/utils_workflow_lipid_declarations.R` | +4 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_workflow_metab_declarations.R` | +4 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_workflow_omics_actions.R` | +26 -1 | no reach | the new refusal asserts that a protected list matches the step; empty list and no list are identical, so it passes; the stopped-run text is a message |
| `R/utils_workflow_omics_da.R` | +1 -0 | no reach | restores a saved list; absent without one |
| `R/utils_workflow_omics_declarations.R` | +163 -39 | cannot rule out (lipidomics, metabolomics) | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged and supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; one line changes the gate for lipidomics and metabolomics: `omicsRuvStep` reads `omicGuiRuvDesignEnabled(binding$omic_type)` instead of the option alone (KIT-315), see the entry note |
| `R/utils_workflow_omics_design.R` | +24 -3 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_workflow_operations.R` | +33 -4 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged; `workflowRequestOperation` selects the first-pass variant only when the request carries the share; the protected filter operation only with a list |
| `R/utils_workflow_prot_declarations.R` | +12 -4 | no reach | supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list |
| `R/utils_workflow_saved_exports.R` | +13 -1 | cannot rule out (lipidomics, metabolomics) | the recorded `ruv_mode` is now `omicNormEffectiveRuvMode(...)` (a record field, KIT-315) and a saved list is stored when present; see the entry note |
| `R/utils_workflow_trx_declarations.R` | +131 -30 | no reach | first-pass only (KIT-313): runs only under the design first_pass_nulls or its replay marker; groups_all_features and none take the earlier branch unchanged and supplied/protected list only (KIT-312): every new branch is gated by a non-empty protected or supplied list (`protected_ids`, `QC_PROTECTED_ARGS_KEY`, `supplied`); empty list = the old code; none and groups_all_features carry no list; one unconditional line checked: `trxRuviiiExportOperation` drops from `newY` the genes that are in the log-CPM but not in the counts, an empty set unless a supplied list was removed, and an export table, not a metric input |

**Verdict.** No hunk reaches the `none` or `groups_all_features` cells of transcriptomics, classic and limpa proteomics or TMT: every new branch is gated by the first-pass design,
a protected or supplied list (empty for these cells), or is a record, marker or text. Reuse stays allowed there under (i) and (ii) per unit; the lifecycle's own `none` cell, re-run,
matched the counted one 118 of 118 (trx), which supports it. For lipidomics and metabolomics (T-L4, ST002402) five files change the entry path (KIT-315, VAL-561: the panel gate,
the single Skip entry, the recorded RUV mode); the cells set the gate option explicitly, so the same branch should run, but it cannot be ruled out by reading. Their `none` and
`groups_all_features` reference cells are therefore **re-run in the same request** (public cell count 7 instead of 6), and the projection below includes them.

**Reading of 5.1 (i) and (ii) for the public run (audit G-03).** `none` is re-run in every request (it is the scorer's baseline), so the reuse that matters is the counted 0.75 cell, the non-inferiority
comparator. Per request, the reference is the `metrics.tsv` and the `records-summary.tsv` of the counted run on `origin/kit-317-baseline-091` (`docs/qa/kit-317/baseline-091/<run id>/`):
R1a 47175225372, R1b 47175231472, R2 (TMT, script 3) 47175237252, R4a 47175248968, R4b 47175255274, R5a (seqc, script 2) 47175260779, R5b 47175266220, R6a 47175272898, R6b 47175278604, R6c 47175284294,
R8 47175297322. Rule (ii): the in-run `first_pass_nulls_legacy` cell's metrics equal the counted `first_pass_nulls` rows exactly, per metric (`k313LcMetricsEqual`, `seconds` excluded), as in the lifecycle
(125 of 125). Rule (i): the pre-RUV sha256 of every cell equals the counted unit's (`records-summary.tsv`). For lipidomics and metabolomics (ST002402, T-L4), (ii) is the actual test of the KIT-315 entry path,
since the re-run of `none` and `groups_all_features` does not exercise the first-pass branch. On a rule (ii) failure, as 5.1 says, the in-run legacy cell becomes the reference for that set, or the set is
reported not comparable; diagnose first, as F6.3 does for the lifecycle: a harness cause (for example the legacy markers not reaching the lipidomics or metabolomics path) is an instrument failure, to be fixed, recorded and re-sent under VAL-54/VAL-537; a package cause (for example the KIT-315 entry path) is a valid result under that fallback and is never re-run.

## F6.10 Public request drafts and projection (audit FZ-04, G-01 to G-05; drafts not on run-tests, nothing sent)
Scope (VAL-623 (a)): the public requests run only the units the ticket's set table names. The ST002402 requests R7 (lipid_s0, lipid_s1) and R9 (lipid_full) are dropped, and Quartet R4a runs the
balanced unit only (`units=re:^qbal$`, no qpair units); these were added by the earlier drafts, not by the ticket, so this conforms to the declared scope and removes no option.
Drafts: `request-drafts-public/k313pub-<request>-39a84f88.json`, 11 requests (p15 DIA, p15 limpa, TMT R0-full, Quartet balanced, Quartet batch, SEQC seqc units only, Schurch, T-L4 A15/C0, C2 and H,
ST002402 s2/s3), no airway, cox, ion1 or `tmt_tech`; options `first_pass_nulls_s075, _s050, _s025, _s010, _legacy` and `none` (plus `groups_all_features` for the lipidomics and metabolomics requests),
package and tools commit 39a84f881.
Interpretation (VAL-623 (b), provisional, owner to confirm): the public cells are design A only for T-L4 (metabolomics; forced: the counted design-B cells are `technical_replicates` and `none` only, so there
is no counted 0.75 comparator) and normalisation N1 only for ST002402 (lipidomics; a choice: N1 is the shipped normalisation, a counted N2 `first_pass_nulls` cell exists but is not repeated, so the s2 guard
covers N1). VAL-623 (c) corrects VAL-622, whose row swapped the omics: T-L4 is metabolomics and ST002402 is lipidomics.
Projection per request (`public-projection.tsv`): counted-plan script minutes (the counted run's own parallel gain; R4b planned 94.0 min, observed 88.5) times the public cells over the counted cells
(transcriptomics: the lifecycle's measured 515 s per quartet unit against the plan's 507.4 s per unit gives 1.015 at six cells; Quartet balanced is the balanced unit's share, 1 - 7,715/11,314 of the counted
r4a cell seconds), plus scoring at the lifecycle's measured 92/515 of the counting time, plus 13.8 min of fixed setup per request (lifecycle: scripts job 23.05 min against 10.2 min of scripts, plus plan and
results 0.9 min), times 4 / 60. The last column is the serial cross-check (units x 515 s scaled by the plan's cost per cell; for Quartet balanced the counted cell seconds of the unit, times 1.2).

| request | set | units | counted cells | public cells | counted plan script min | projected script min | projected job min | core-h (all cells) | core-h without s050 | core-h also without lipid s010 | serial cross-check script min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R1a-dia | p15 DIA | 1 | 6 | 6 | 63.9 | 63.9 | 89.1 | 5.94 | 5.1 | 5.1 | 91.0 |
| R1b-limpa | p15 DIA with limpa | 1 | 6 | 6 | 70.7 | 70.7 | 97.1 | 6.48 | 5.55 | 5.55 | 73.0 |
| R2-lfq-tmt | tmt | 1 | 6 | 6 | 21.2 | 21.2 | 38.8 | 2.59 | 2.31 | 2.31 | 48.0 |
| R4a-trx-quartet-bal-pairs | Quartet RNA balanced (qbal, one unit) | 1 | 5 | 6 | 28.1 | 28.5 | 47.4 | 3.16 | 2.78 | 2.78 | 72.0 |
| R4b-trx-quartet-batch | Quartet RNA (qbatch x21) | 21 | 5 | 6 | 94.0 | 95.4 | 126.3 | 8.42 | 7.17 | 7.17 | 180.0 |
| R5a-trx-airway-seqc | SEQC (6 sites) | 6 | 6 | 6 | 36.4 | 36.9 | 57.3 | 3.82 | 3.34 | 3.34 | 114.0 |
| R5b-trx-schurch | Schurch (full + 10 draws) | 11 | 5 | 6 | 22.4 | 22.7 | 40.6 | 2.71 | 2.41 | 2.41 | 189.0 |
| R6a-metab-a15-c0 | T-L4 A15 and C0 (design A only) | 11 | 8 | 7 | 73.0 | 63.9 | 89.1 | 5.94 | 5.22 | 4.51 | 60.0 |
| R6c-metab-c2 | T-L4 C2 (design A only) | 10 | 8 | 7 | 37.7 | 33.0 | 52.7 | 3.51 | 3.14 | 2.77 | 55.0 |
| R6b-metab-h | T-L4 H (20 half-units, design A) | 20 | 6 | 7 | 109.1 | 127.3 | 163.8 | 10.92 | 9.49 | 8.06 | 150.0 |
| R8-lipid-s23 | ST002402 lipid_s2/s3 (N1 only; provisional) | 20 | 11 | 7 | 185.9 | 118.3 | 153.2 | 10.22 | 8.89 | 7.56 | 194.0 |
| **TOTAL** |||||||| **63.71** | **55.4** | **51.56** | 1226.0 |

Ceiling (VAL-622, in force): 100 core-h for the 5.4 public run; 11.09 spent, 88.91 left. All three variants are within it: 63.71 core-h with every cell, 55.40 without the 0.50 cells, 51.56 also without the lipidomics
0.10 cells. No cell is dropped (VAL-622: the F4 omission order is not used). Quartet balanced (R4a) may run about 1 core-h over its projection (H-04: the balanced cells took up to 1,225 s each in the counted run and the public layout puts two cells in each of chunks 1 and 2, about 40 min; preparation also builds the three Quartet sets); its 97-minute timeout covers it. The independent audit (Addenda 1 to 3) is done and the requests are sent under this ceiling.

`counted.R` timeouts (audit G-04): each is at least 1.5 x the counted run's own `counted.R` time (the drafts keep the larger of that and 1.6 x the projected script minutes); each request's sum is below the 300-minute limit of the `scripts` job (`run-tests.yml` `timeout-minutes`; the longest, R8, is about 13 min setup + 228 + 30 = 271 min).

| request | counted run (baseline-091) | counted.R observed min | 1.5 x observed | draft timeout min |
|---|---|---|---|---|
| R1a-dia | 47175225372 | 102.7 | 155 | 155 |
| R1b-limpa | 47175231472 | 66.5 | 100 | 114 |
| R2-lfq-tmt | 47175237252 (script 3) | 34.9 | 53 | 53 |
| R4a-trx-quartet-bal-pairs | 47175248968 | 64.1 | 97 | 97 |
| R4b-trx-quartet-batch | 47175255274 | 88.5 | 133 | 153 |
| R5a-trx-airway-seqc | 47175260779 (script 2) | 31.1 | 47 | 60 |
| R5b-trx-schurch | 47175266220 | 28.3 | 43 | 43 |
| R6a-metab-a15-c0 | 47175272898 | 43.6 | 66 | 103 |
| R6c-metab-c2 | 47175284294 | 44.6 | 67 | 67 |
| R6b-metab-h | 47175278604 | 112.4 | 169 | 204 |
| R8-lipid-s23 | 47175297322 | 151.6 | 228 | 228 |

Group counts of the public designs (taken from the committed notes of the public data sets, `declaration-inputs.md`, `plan-config.tsv`, `PREP-NOTES.md`; no values copied, `data/benchmark/` not opened):
- p15 DIA and limpa (`p15-full`): 16 runs, four mixes, so 4 groups and six pairwise contrasts; 4 per group if the 16 runs are balanced over the mixes (derived).
- TMT (`R0-full`): 50 samples (5 plexes x 10 channels), 5 groups (`L0125`, `L05`, `L0667`, `L1`, `Norm`); `Norm` is on two channels per plex, so 10 per group if the other levels are balanced (derived).
- Quartet RNA: 4 groups in the set (D5, D6, F7, M8; 3 per group, F3); the `qbatch` units are two-group, 6 samples (3 per group), as the lifecycle's own record shows (groups 2, samples per group 3).
- Also, from F3 and the plan: SEQC 2 groups per site (8 per group at 16 samples); `schurch_n6` 2 groups of 6, Schurch full 2 groups (size not read); T-L4 design B 4 groups (15 per group); ST002402 2 groups, 12 samples per unit.

## F6.11 Freeze of the public harness (2026-12-05)
Frozen: F6.1 to F6.10 at `kit-313-public` d2d8b5d60621ae24fdf6841ce2c9ac7de58a818b (docs-only descendant of the run commit 39a84f881812c056b9f170dfbf61221d0b0b02c2; `git diff 39a84f881 d2d8b5d60`
over `R tests DESCRIPTION NAMESPACE src inst` and `kit-159`, `kit-295`, `kit-317` is empty). The 11 requests of `request-drafts-public/` are sent under the 100 core-h ceiling (VAL-622/623) with
`package_commit` and `tools_ref` 39a84f881; the independent audits (Addenda 1 to 3) are READY. Results are read as F6.8 and F6.9 declare.

## F6.12 Public run readings (agent, 2026-12-06)
Run commit 39a84f881 for every request. 15 runs sent, cumulative 85.04 core-h of the 100 ceiling (11.09 before the public run); per-run rows in `runs.tsv` and `spend.tsv`.
Ten requests have results; R4a (quartet balanced) has none: its `counted.R` step died with exit 143 (runner shutdown signal) about 23 to 25 minutes after start in all three attempts
(47506201730, 47520533114, 47529684819), no result written; two of the three attempts count under VAL-54 and VAL-537 waives the cap. The cause is not established (a memory or disk exhaustion of the runner is the open guess; no log with counts was read). The R4a split below replaced it.
Instrument events: R5a first send hit its 60 minute draft timeout (exit 124); it is a kept partial result (audit F-01): it holds 30 of 36 cells, all exactly equal to rs2; the first R5a re-send (rs1) ran to the end but its declared output names carried `-rs1-rs1` (my generator bug), so nothing was collected; rs2 corrected both and is the R5a result of record.

Rule (i) holds per option (audit F-03): in limpa the `none` cell's pre-RUV hash differs from the first-pass cells', in the counted run as well, and the new run reproduces both. Rule (i)/(ii) readings, reference = counted baseline-091 of each request (exact equality, `seconds` excluded): every unit of r1a, r1b, r2, r4b, r5a (six SEQC sites), r5b, r6a, r6b, r6c and r8 passes both.
The baseline variants not asked for (designs B and N2) and the baseline-only airway-full unit are outside the comparison. No harness cause and no package cause (the KIT-315 entry path included) was found, so no unit is "not comparable".
All 18 scorer pins ok in every run.

F6.8 reading (the control count is read from the cell's own record; `ruvFirstPassKeepCount(T, s, 0, "ceiling")` for s 0.75, 0.5, 0.25, 0.1): p15 DIA control_set_n 3484/2323/1162/465, F 4834: the band is the single value T = 4645 (complete case T = F does not fit, 189 features were not tested); p15 limpa 4575/3050/1525/610, F 6099: band T = 6099 (complete case); TMT 3475/2317/1159/464, F 4633: band T = 4633 (complete case). Legacy control_set_n equals the s075 cell in all three. RUV applied in every cell. PASS.

5.4 non-inferiority readings against the counted 0.75 cell (a set fails a share when any of its measures fails):
| Set | s050 | s025 | s010 | note |
|---|---|---|---|---|
| SEQC (6 sites), median calls | pass | pass | pass | calls rise with a smaller share; legacy collapses to a median of a few calls |
| Schurch n6 median TPR (0.694 at s075) | pass (0.733) | pass (0.748) | pass (0.747) | legacy 0.200 |
| Schurch full TPR (0.895) | pass (0.947) | pass (0.979) | pass (0.983) | legacy 0.140 |
| Quartet batch median TPR (0.836) | pass | pass | pass | legacy 0.084; Quartet balanced: no result |
| p15 DIA FDP, each contrast | pass (largest rise 0.049, contrast D-C) | FAIL (D-B +0.053, D-C +0.060) | FAIL (D-B +0.084, D-C +0.085) | |
| p15 limpa FDP, each contrast | pass | pass | pass | largest rise 0.013 |
| TMT TPR and FDP | pass | pass | pass | largest FDP rise 0.031 (s010) |
| T-L4 median level TPR and Pearson (levels c0, h, c2) | pass | pass | pass | per-level Pearson drop at s010 in c2 D5-D6 0.059 is inside the median-level rule |
| ST002402 s2 median false calls | pass (0 and 0) | FAIL (Pos 93 vs 0) | FAIL (Pos 187 vs 0) | s3 reported only: Pos 6.5 at s075, 101 at s050 |
T-L4 reading (PROVISIONAL, owner to confirm, audit F-02): the median over the three levels (c0, h, c2) of the per-level mean over contrasts; the ticket does not define "level" beyond that, so this is a stated choice.
These are valid results, not re-run. The guards apply to the selected share, 0.75, where new equals counted exactly (rule (ii)); the s025 and s010 failures in DIA and ST002402 s2 are supporting evidence only and disqualify nothing (audit F-07). Quartet balanced is read below.

Reported measures (audit F-06; no verdict): Quartet batch cross-batch Pearson, median over pairs, s075/s050/s025/s010/legacy/none = 0.759/0.765/0.767/0.758/0.239/0.817.
p15 recall at precision 0.98, mean over the six contrasts, s075/s050/s025/s010 (legacy equals s075): DIA 0.610/0.605/0.604/0.586; limpa 0.433/0.423/0.428/0.418.
T-L4 median-level Pearson s075/s050/s025/s010: 0.826/0.828/0.827/0.824 (levels c0 0.826, h 0.872, c2 0.815 at s075).

### F6.13 R4a split (instrument change for R4a only; coordinator go 2026-12-06, VAL-537)
Three attempts of the one R4a request died with no result (exit 143 in counted.R, 23 to 25 minutes in). `counted.R` runs a unit's cells in four parallel chunk processes (`run_cells(..., 4L)`), and the six cells of qbal at once are the probable memory load; the split changes how the job is run, not what is measured. The deaths cannot be tied to the new-estimator cells specifically (no cell result survived), so this is reported as a possible memory finding for the coordinator, not classed as proven instrument.
Split: sp1 = first_pass_nulls_s075, s050; sp2 = s025, s010; sp3 = legacy; the same package commit and tools ref 39a84f881, each in its own job. `counted.R` adds the unit's `none` cell to every request (the scorer takes it as the cell's baseline run), so each split holds a `none` cell although `opts=` does not name it (audit point 1): sp1, sp2 and sp3 each hold 131 `none` rows.
Static read before sending: the scorer pairs each cell with the `none` cell of its own unit inside the request, so no scoring logic, threshold or expectation needed a change and no merge step was written; the reading merges the three `metrics.tsv` files by option (the three `none` cells are identical and equal the counted `none`).
Projection: about 3 core-h each, worst case 72 minutes each under the timeouts (counted 40, scorer 20) = 14.4 core-h in all, 99.4 cumulative; sent.
Results: sp1 47538482973, sp2 47538486192, sp3 47538489212, all success, 18/18 scorer pins ok, none partial; core-h 2.68, 3.07, 1.67 (cumulative 92.46).
Rule (ii) for qbal against counted 47175248968: the legacy cell equals the counted `first_pass_nulls` rows exactly (138 rows) and each of the three `none` cells equals the counted `none`. Rule (i): the pre-RUV hash (ad1ecef3...) equals the counted one in every cell (the counted qbal has one hash for all options).
5.4 Quartet balanced (one unit, contrast D5-D6): TPR s075/s050/s025/s010 = 0.9984/0.9984/0.9984/0.9984 (none 0.9962, legacy 0.8637): pass at every share. FDP 0 at all four shares (legacy 0.0019). Calls 16979/17010/17008/16990 (legacy 10507, none 11729). Pearson: not available for qbal (single unit, no pairs).

### F6.14 Addendum 1 record fixes (appended; earlier text stands)
- A1-02: the first R5a send (47506206501) is a kept partial result: 30 of 36 cells, the six seqc-NVS cells missing, the other 7,005 metrics identical to rs2 (row added in `runs.tsv`).
- F-07 slip: "new equals counted exactly" is prediction P1, not rule (ii), and it holds outside transcriptomics only. Rule (ii) compares the in-run legacy cell with the counted rows; in transcriptomics new differs from counted by design, so the F-07 sentence applies to the non-transcriptomics guards only.
- F-06: T-L4 level-h Pearson at s075 recomputes as 0.876 (mean over the three contrasts of the median over the ten splits: 0.8926, 0.8574, 0.8771) against the 0.872 stated in F6.12 (the mean of all 30 split-by-contrast medians). The audit's definition is the one confirmed; level h is 0.876. The median level does not move (c0 0.826, h 0.876, c2 0.815: the median is c0 0.826).
- A1-01: in qbal `pvca_label` occurs three times (value NA) on both sides, so the frozen `k313LcMetricsEqual` would report 137 of 138 rows matched. The 138 rows are identical as a set.

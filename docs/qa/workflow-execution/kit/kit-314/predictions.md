# KIT-314 Part A: predictions (frozen before the code; Part B to D predictions are in their own commits)

Files: `R/func_omics_design_shared.R` (`omicBatchDeclaration` and three small builder helpers), `R/mod_omic_design_builder.R` (shared UI tab controls, one observer, the save check), `R/mod_prot_design_builder_ui.R` (the same two controls), `tests/testthat/test-kit314-batch-declaration.R` (new), NEWS.md is Part B.

## Contract (R3-01, frozen with the first commit)
`omicBatchDeclaration(design, group_column)` returns `list(declared, n_levels, class, group_df_added, residual_df, inestimable_pairs)`:
- `declared` TRUE when every sample (with a group) has a non-empty `batch` and there are at least two distinct values; `n_levels` the distinct non-empty values (0 without the column).
- `class` for the batch term alone (k = 0): `"aliased"` when rank(X1) - rank([1, B]) < g - 1; else `"too_few_df"` when `residual_df` < 1; else `"estimable"`; NA when not declared.
- `group_df_added` = rank(X1) - rank([1, B]); `residual_df` = n - rank(X1); NA when not declared.
- `inestimable_pairs`: data frame (`group_a`, `group_b`), the group pairs whose contrast is not estimable in `~ 0 + group + batch`; zero rows otherwise.
The combined option's availability (k = 1) is residual_df - 1 >= 1, worked out by Part B, not in `class`. Threshold: the package's one residual degree of freedom (coordinator).

## Tests (new file, base = b89778cac)
| Group | Base | Head | Mechanism |
|---|---|---|---|
| T2 (every `omicBatchDeclaration` case: declared/not, class table, residual_df, group slot, pairs, k=0 definition) | FAIL (all) | PASS | `could not find function "omicBatchDeclaration"` |
| T1 save and assign: shared (trx) builder and proteomics builder save an entered batch into `batch`; clearing; two levels per assay | FAIL | PASS | no `assign_batch` input: the design keeps NA |
| T1 partial entry refused at save, naming the samples, no result set | FAIL | PASS | base saves the partial column |
| T1 guard (head against head): a design saved with no entry equals the one saved with the box cleared (no `batch` column in either); base identity is carried by the dependents' saved-design expectations (named in the dependents list), not by this row | PASS | PASS | unchanged path |
| T1 guard: an imported/prefilled `batch` loads and is kept by the initial state (shared) and by the proteomics sync (kept: test-prot-04-design.R:1596) | PASS | PASS | existing behaviour; edit-after-prefill row FAILS on base (no action) |

## Dependents (expected differences, named)
- `test-omic-design-module.R`: the digests `lipid_frame`, `trx_frame`, `trx_builder`, `builder`, `metab_frame`, `metab_builder` differ by the new controls (their `expect_identical` lines fail on head); the output-name list and every behaviour assertion unchanged.
- `test-prot-04b-design-server-shared.R` and `test-applets-direct-shared.R:154`: the frozen proteomics UI digest(s) differ; saved-design and notification assertions unchanged.
- Dependents request (35 files, base b89778cac against head): the three above, `test-omic-design-module.R`, `test-prot-04-design.R`, `test-prot-04a-design-module-characterization.R`, `test-workflow-ui-shared.R`, `test-kit247-design-resave.R`, `test-kit247-resave-no-session.R`, `test-kit222-replicate-keys.R`, `test-kit256-tech-rep-selection-cleared.R`, `test-kit277-resave-carried-through.R`, `test-kit128-design-replicates.R`, `test-omics-design-core.R`, `test-prot-design-core.R`, `test-prot-design-log2.R`, `test-prot-design-save-preflight.R`, `test-prot-import-tmt-direct-shared.R`, `test-lipid-13-design-builder-seams.R`, `test-lipid-13a-design-module-characterization.R`, `test-lipid-13b-design-wrapper-characterization.R`, `test-lipid-14-design-module-seams.R`, `test-metab-04-design-module-characterization.R`, `test-metab-02x-clean-design-matrix-characterization.R`, `test-trx-design.R`, `test-omics-design-import-refusal.R`, the four `test-module-ci-*-design.R` and `test-module-ci-trx-app.R`, the four `test-gui-entry-*.R`, `test-workflow-gui-memory-lifetimes.R`. A frozen UI digest or input-name list in any of them that holds the builder differs by the two new inputs (`batch_value`, `assign_batch`) and the help text; the run names each. Anything else differing is a finding.
- All others (`test-kit247-design-resave.R`, `test-kit222-*`, `test-kit256-*`, `test-kit277-*`, `test-kit128-*`, `test-omics-design-core.R`, `test-prot-design-*`, `test-lipid-13*`, `test-lipid-14*`, `test-metab-04*`, `test-trx-design.R`, `test-prot-04*`): same. Stored references do not change; the drift is accepted until VAL-410.

## R CMD check, install
No new NOTE/WARNING; undocumented-argument checks do not apply (`@noRd`). Install passes.

## Cost (Part A share of the 77 core-h engineering ceiling)
Install 0.8; new file base+file about 1.0 (small file, the lane's fixed cost dominates); R CMD check two sides 2 x 2.2 = 4.4; design dependents (about 18 files, none of the heavy lane `test-kit129-run-path.R`) 4 to 8. One pass 10.2 to 14.2 core-h; with re-sends of failed lanes only up to 25 core-h. The remaining 52 core-h of the 77 are for Parts B and the merged head.

## IA-01 re-send (VAL-54 instrument re-send 1 of 3)

test-kit247-design-resave.R alone, base b89778ca against head 91d97960, `file_timeouts` 90 minutes. Predicted: 190 passed, 0 failed, 0 skipped, 0 errors on both sides, outcome `same`. The 45-minute limit in 47317595517 was a request defect.

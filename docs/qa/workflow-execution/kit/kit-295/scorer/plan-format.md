# KIT-295 scorer: the plan file and the in-job interface

The scorer reads one **plan file** per request: a tab-separated table, **one row per run (cell)**. The runner side writes it
(from its `cells.tsv` and the declaration); the scorer never infers an option's class, a nuisance, a truth or a frame from the
files. Column names are exact; an unknown `option_class`, `key_adapter` or truth mode, a missing required column, a duplicate
run, a `baseline_run` or `full_run` that is not in the plan, a `batch_main` that is not a nuisance column, or a `primary`
without exactly two groups is refused by `scReadPlan`.

## Required columns

| column | meaning |
|---|---|
| `run` | the cell id; the record folder `<records>/<run>/record.json` and the private table folder `<cells>/<run>/` |
| `set`, `unit`, `option`, `route` | identity (set id such as `p15`, unit within the set, the RUV option, the route) |
| `option_class` | `none`, `correcting` or `w_in_model`, decided by route x option per KIT-295 6.1. `correcting`: the test reads `matrix.tsv` (the corrected matrix), PCA on it. `w_in_model`: W is in the test model; the PCA matrix is `matrix_display.tsv` when the cell wrote one, else `matrix.tsv`; the values the test uses are `matrix.tsv` when a display exists, else `matrix_pre_ruv.tsv` (the uncorrected values); **W must be in `ruv.tsv`** or the partial R^2 and the sensitivity representation are "not computed: W not in the outputs" |
| `baseline_run` | the `none` run of the same set, unit, variant and design (the run itself for `none`) |
| `design_file` | the sample sheet (`sample`, `group`, and every nuisance or replicate column named below). Samples are matched to the matrix columns exactly, else after lowercasing |
| `primary` | the two groups of the primary contrast, `g1,g2` (the first is the sign-rule group) |
| `key_adapter` | `identity` (DA `feature_id` is the truth key), `assay_feature` (`<assay>:<feature_id>`, KIT-165) or `featureKey` (the preparation's `featureKey(feature_id, arm)`, supplied as `key_fn`) |

## Optional columns (default in brackets)

`variant`, `design` (blank): part of the unit identity for the agreement grouping.
`level` (blank): the units of one level (for example the ten units of a lipid level); runs with the same `level` and `option` are aggregated into unit medians and across-unit intervals.
`band`, `n_samples`, `exemplar_candidate` (blank, blank, TRUE): omic band (for example `proteomics_dia`, `proteomics_tmt`, `transcriptomics`), the set's sample count, and whether the set may be the exemplar (KIT-295 9.2 item 4).
`nuisance_cols`, `nuisance_types`, `batch_main` (blank): comma lists of design columns used as the nuisance of the partial R^2 (each `categorical` or `order`; an `order` column is a numeric covariate such as the run rank, 1 df); `batch_main` is the one categorical column used by the silhouette, LISI and PVCA ("not computed: the nuisance is an order" for an order, "no batch" for blank).
`rep_col` (blank): the design column of the replicate groups (`tmt_tech`, T-L4 `<batch>_<material>`) for the technical-replicate agreement.
`treat_lfc` (0): the route's fold-change threshold from the input ledger (the calibration label "conservative by construction" when not 0).
`truth_dir`, `truth_ids`, `truth_modes`, `truth_frame_rules`, `truth_complete_null` (blank, `truth`, `standard`, `uncentred`, FALSE): parallel comma lists, one entry per truth of the run (IonStar: `share,fold`; SEQC: `qpcr,ercc`). Truth tables are read from `<truth_dir>/<truth_id>/<truth_contrast>.tsv` (columns `key, class, expected, truth_status, reason`, optional `direction` and `species`) or supplied by `truth_fn`. Modes: `standard` (FDP, TPR, fold-change error), `quartet_rna` (no FDP), `tl4` (no FDP; control false calls and reference wrong-sign counts), `all_null` (false-call count and rate; no TPR), `qpcr` (fold-change error only; offset and centred rmsd of KIT-163), `none`. Frame rules: `uncentred`, `ecoli` (E. coli-centred, needs a `species` column in the truth table; the offset is the option's median error over the E. coli keys it tested, per contrast). `truth_complete_null` TRUE only where every tested feature has a class (PXD055981, Cox, IonStar, TMT, ST002402): the true-null share is written only then.
`contrast_map` (blank): a TSV `set, app_contrast, truth_contrast` mapping the app's `da.tsv` contrast labels to the cited ticket's contrast names; `primary_contrast` is the app label of the primary contrast (for the table twin).
`controls_file`, `controls_untested`, `controls_tested_label` (blank, FALSE, FALSE): the declared supplied-control keys (used when no truth nulls exist); `controls_untested` TRUE for lipidomics and metabolomics `supplied_controls` ("not tested: the option leaves them out"); `controls_tested_label` TRUE where a route tests its supplied controls ("used to estimate W: few calls by construction").
`assays`, `display_assay` (blank): restrict the assays scored; the assay shown in the table twin (default: the first).
`sens_exact`, `linear_label` (FALSE, FALSE): TRUE `sens_exact` where the sensitivity representation is exact (unweighted least squares); TRUE `linear_label` for transcriptomics, DIA with limpa and T-L4 design B ("linear approximation of the test's model" on the partial R^2 and sensitivity rows).
`bootstrap`, `seed` (FALSE, 1): the feature-resampling intervals (B = 2,000), written as supplementary rows only.
`pair_group`, `pair_shared_file` (blank): runs of one pair group and option are the units of the cross-batch concordance; the shared file is a TSV `unit_a, unit_b, shares` (TRUE where the pair shares a batch, run or library).
`full_run` (blank): for a draw (`schurch_n6`), the run id of the same option's full-design cell.

## Interface for the runner (called inside each counted job)

```r
source(".../scorer/scorer-lib.R"); source(".../scorer-cell.R"); source(".../scorer-set.R")
metrics <- scScoreRuns(plan,            # the plan data frame or path
                       records_dir,     # <records>/<run>/record.json
                       cells_dir,       # <cells>/<run>/{da,matrix,matrix_pre_ruv,matrix_display,ruv,...}.tsv (private)
                       out_dir,         # only these files leave the job
                       truth_fn = NULL, # function(truth_id, truth_contrast, row) -> truth table, else the truth_dir files
                       key_fn   = NULL) # the preparation's featureKey (for key_adapter featureKey)
```

Files written to `out_dir`: `metrics.tsv` (long: run, set, unit, level, option, measure, assay, contrast, detail, value, status),
`set-summary.tsv` (unit medians and intervals), `ks-level.tsv`, `agreement.tsv`, `pair-concordance.tsv`, `pair-summary.tsv`,
`subsample.tsv`, `subsample-summary.tsv`, `set-unpaired.tsv`, `exemplar.tsv`, `table-twin.tsv`. A set-level measure pairs cells, so
the cells it pairs must be in the same job (all options of a set; a draw with its full design; the units of a pair group); a pair whose
partner is absent is listed in `set-unpaired.tsv` and not scored. An error in one run is a `scorer_error` row (class and message
hash), never an abort. A refused or failed cell is `not computed: refused at <step>, <class>` (or `failed at ...`), never a zero.

## What the runner side must write (the scorer reads, it does not infer)

- `ruv.tsv` with W (`sample`, `factor`, `w`) for every `w_in_model` cell of proteomics designs, limpa covariates and
  transcriptomics (KIT-295 agent; the scorer reports "W not in the outputs" otherwise).
- `record.json` with `ruv_record` (`k_proteomics$best_k`, `k_trx$k`, `k_omics`, `assay_without_factors`) and `tables` (name, columns,
  rows, sha256): the scorer's k and the hash check read them.
- The plan file, the design files, the contrast map and the truth tables (or `truth_fn`), and `key_fn`.

## Blind schema check

`Rscript scorer-run.R schema-check --records <dir> --cells <dir> --plan <plan.tsv> --out <dir>` checks columns and types of every
output, and per plan run: the table hash of `matrix` against `matrix_pre_ruv` by option class (equal for `none`; different for
`correcting`; the display different from `matrix` for `w_in_model` with a display), the design samples against the matrix columns
(exact or lowercased, with the unmatched count), the truth-key coverage (counts: tested features, unmapped, in the truth, per
contrast) and the contrast labels against the contrast map and the truth files. The output holds no value of any table.

## Round 3 additions (Declaration read 3, part 1)

New optional plan columns (writer side: the KIT-295 agent fills them; the scorer reads them):
- `nuisance_readings` (blank): semicolon-separated readings, each a comma list of `nuisance_cols` (`batch;side` for the T-L4 C sets, `batch;protocol` for Quartet). One partial R^2 per reading (first reading detail `option`/`baseline`, the others `option [side]`); blank = one joint model of all the nuisance columns. A constant column (one batch in a unit) is "no nuisance factor within a unit (one batch)".
- `rep_from` (blank): builds the replicate groups from the sheet: `col1,col2` (pasted with `_`) or `regex:<re>` on `sample` (capture groups pasted with `_`, T-L4 `<batch>_<material>`, e.g. `regex:^tl4_(b[0-9]+)_([a-z0-9]+)_[0-9]+$`); overrides `rep_col`.
- `primary_file` (blank): the runner's `primary.txt`; the plan check compares its first line with `primary` (reversed or different primary is a fail row).
- `level` blank: filled from the unit then the set id by `scDeclaredLevel` (`lipid_s0..s3`, `lipid_full`, `tl4_c0`, `tl4_c2`, `tl4_h`, `seqc`, `quartet_pairs`, `quartet_batch`, `schurch_n6`); a given level is kept. Unit medians, intervals and KS levels group by level, **variant and design** and option.
- `metrics.tsv` now carries `variant` and `design`.
- Contrast map orientation: an app label reversed against the truth contrast flips the sign of log2FC for the truth rows (row `contrast_orientation` = -1); an undeterminable orientation gives "not computed: contrast orientation unknown" for the truth rows. The plan check reports every label's orientation.
- k per assay: from the record (factors per assay first), else the cell's `ruv.tsv` k per assay; an assay with no recorded factors in a mixed-refusal cell is 0 with the note.

## KIT-317 additions (new columns and classes: blank or FALSE is the 0.9.1 behaviour; SC-2 acts on the existing `design` and `variant` columns and is declared below)

- `option_class` also accepts `batch_in_model` (SC-7): the declared batch is a term of the test model, there is no W. The cell's matrix is the pre-RUV matrix; separation, silhouette, PVCA, LISI and RLE of the option side read "not computed: batch held in the model"; the baseline side is computed. `groups_all_features_batch` is class `w_in_model` with `batch_in_model` TRUE.
- `batch_in_model` (FALSE): writes the row `partial_r2_nuisance_in_model` (SC-5): the declared batch (`batch_main`) is fitted in the model.
- `supplied_controls_file` (blank; SC-1, F3): the keys, in the truth key space, of the controls the cell took out of the test. Per (cell, truth set): all truth nulls in the list gives the status of VAL-553 on FDP, null call rate, null calls, false calls, true-null share, the null error rows and recall at precision (no wrong-sign-only FDP is written); some nulls in the list gives the measures on the nulls left with the row `null_class_label` (e.g. "nulls = human only"); every case writes `truth_n_null_tested`, `truth_n_null_truth`, `truth_family_size`, `truth_family_positive_share` and the family labels. The reading is the constant `SC_SUPPLIED_NULL_READING` (owner Q1, VAL-586: reading a).
- `null_error_summary` (FALSE; SC-4): median, 95th and 99th percentile of the absolute null fold-change error, and the count and share above `SC_NULL_ERROR_BOUNDS` (0.5 and 1.0 log2), per truth frame, for the truth modes `standard`, `tl4` and `all_null`; a frame that is not computed carries its own reason (e.g. "no E. coli key tested").
- `truth_frame_rules` also accepts `species:<name>` (SC-6): the frame centred on the tested keys of that species (`species:human`, the secondary Cox reading).
- `split_pair` (blank; SC-3): the parent id of a split (`H01a` and `H01b` carry `H01`). The pair groups stay as 0.9.1 writes them (`split:H01` to `split:H10`, one pair each); `pair-split-summary.tsv` aggregates the pairs whose two units carry the same `split_pair` across the groups, per (level, option, design, variant, assay, contrast): n_pairs, median, min, max, p2.5 and p97.5 (type 7, from 10 pairs).
- SC-2 (changes the layout in keyed jobs): pair tables pair within (pair group, option, design, variant). In a job whose pair-group rows name a design or variant, `pair-concordance.tsv` and `pair-summary.tsv` gain `design` and `variant` columns on every row, and the pairs that joined different designs or variants are gone (the R-05 repair); a plan with no design or variant writes the 0.9.1 files byte for byte.
- Plan errors (I-01): `option` `batch_in_model` with another `option_class`, or `groups_all_features_batch` without `batch_in_model`, stops the cell with the class `sc_plan_inconsistent` (a `scorer_error` row). `k295-plan-check` (`kit-317/scorer/k317-plan-check.R`) checks a generated plan before the request commit.
- `truth_n_null_in_list` (SC-1): the number of truth nulls named in the supplied list, beside `truth_n_null_tested`; a supplied cell with no truth null tested reads the VAL-553 status ("no truth-null feature was tested").

## KIT-435 addition (the per-feature export for the accuracy figure)

- `export_features` (`FALSE`): `TRUE` writes one row per tested feature of the cell for every truth id of the plan row (columns `SC_FEATURE_COLS`: run, set, unit, route, option, variant, design, assay, contrast, truth_contrast, orientation, truth_id, feature_key, truth_status, role, truth_class, species, expected, theta, log2fc in the truth contrast's orientation, p, adj_p (the app's Benjamini-Hochberg value), called) to `<features_dir>/feature-lfc-<set>-<route>.tsv`, a private folder that never is the output folder; `truth_only` leaves out the features with no truth row and counts them (`feature-export-status.tsv`); `aggregate` writes counts only (`feature-agg-<set>-<route>-<bins|grid|centred>.tsv`: no feature key, no per-feature value; the Cox mode). Anything else, or the column absent, is the earlier behaviour byte for byte. The plan writer sets it only in a request with `K295_FEATURE_EXPORT=1`, from `K435_EXPORT_CELLS` (plan-writer.R). `score-job.R` encrypts every `feature-lfc-*.tsv` to the laptop-only key (`k295EncryptFeatureFiles`) and writes only the encrypted files to the output.
- `scScoreRuns(..., features_dir = NULL)`: the private folder of the per-feature files. A cell whose export fails is listed in `feature-export-status.tsv` as `not exported` (error class and message hash) and its metrics are unchanged.
- The Cox centred call count uses a limma refit of the cell's private `matrix.tsv` by group (`scRefitModerated`: `lmFit`, `contrasts.fit` per contrast label of the DA table, `eBayes` with the cell's recorded `eBayes_trend` and `eBayes_robust`: the analysis record's value, the installed default TRUE when a readable record holds none (the check row says so in `ebayes_source`), and "not computed: settings not recorded" when the record cannot be read) only after the refit reproduces the DA table's raw p (relative deviation below 1e-6) and its log2 fold change (`scMatchModerated`); otherwise the count is not computed ("moderated check failed"), with no fallback. It is labelled post hoc.

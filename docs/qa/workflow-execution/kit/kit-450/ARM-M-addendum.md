## KIT-450 arm M (median), rev 2

Declared 2026-12-18 AEDT. Rev 2 replaces rev 1 (commit `91657609c`, sha256 `81fc6f5d...e68`, kept in the history) after the coordinator's ruling: arm M is **not** the app's `scale` option; it is a median centring done in the harness. Authority: ledger VAL-1136 item 4 (owner: "yes do it - will also solve why we had < proteins in ICU"; one further pre-declared arm, about 1 rh, result read either way). Analyst: Sonnet 5.5. Status: **ADDENDUM rev 2, final once its sha256 is committed in the coordinator's ledger row after an Opus plan audit. No script changed, nothing pushed, no runner job started.** Post hoc relative to KIT-447 and KIT-450 B and C, and not blind: the B and C numbers below are read from this ticket's R2 and the results audit. Wording as in the ticket header ("met the declared prediction (post hoc, descriptive)"). Nothing here changes VAL-1031, VAL-1107, the KIT-447 outcome or the B and C readings. The ticket above is unchanged; ticket sections 2 to 5, 8 and 9 apply as they stand except where this addendum says "changed".

Read for this addendum: AGENTS.md; KIT-450.md (declaration rev 2, R1 to R3); the plan audit; the results audit (K450R-06, the shift by decile); `R/func_prot_s4_norm_methods.R`, `R/func_lipid_s4_normalization_methods.R`, `R/func_metab_s4_transformation_methods.R`, `R/utils_omic_gui_config.R`; the kit-450 scripts, patch and workflow on `522650fdd`. No KC data and no benchmark file read.

### M0. What this arm is, and is not

**This is a harness transform, not an app option.** The app has no median-centring option for proteins, lipids or metabolites: its between-sample methods are cyclic loess (default), quantile, "Scale (Median Absolute Values)" and none. The `scale` option calls `limma::normalizeMedianAbsValues`, which divides each sample's log2 values by a per-sample factor (a multiplicative rescale of log2 values, shift proportional to abundance); it is therefore not a constant shift and is **not** used. Arm M is computed in the harness, on the runner, from the none arm's matrix; no code in `R/` is added or changed; the result says nothing about what an app user can select. A user cannot obtain this arm in the shipped GUI.

### M1. Purpose

To separate, per omic, "any between-sample normalisation changes the calls" from "the cyclic loess shift, which depends on abundance, changes the calls". A median centring is a constant shift per sample by construction: every feature of a sample moves by the same amount. Reference points: the counted run (cyclic loess) and the none arm of C. For proteins the question includes the shortfall of ICU "higher" calls (counted 56; none 105; authors' data in our design 118; textbook pipeline 113). Both outcomes are read and reported. A result near either end is informative, and neither is expected here.

### M2. Construction (exact)

Per omic (protein, lipid, metabolite), one **none unit**, exactly as in C: the benchmark's own `full-proteomics`, `full-lipidomics`, `full-metabolomics` (kind `full`, 100 patients, seed as in ticket section 2, one R process per unit, enrichment and membership skipped, same pins: BIND `32385fc1`, harness `4b3aeb60f`, `/opt/R/4.6.1/bin/Rscript`, snapshot library, arm `nonorm` = shipped defaults with the between-sample method set to `none`). Then, on the runner, in a new step `median450.R` after the unit:

1. **Matrices.** Two runner-private matrices of the none unit are read: (a) the **normalisation-step matrix** N, the matrix of the state after the between-sample step (for `none` it equals the one before, max difference 0, as checked in R2), log2 scale; (b) the **DA-input matrix** D, the matrix the app's DA step fitted (the state read by DA, after every step the app applied after normalisation, e.g. the correlation filter), read by the same `k450_matrix` reader. A check: D equals N on the shared features and samples (max abs difference 0); otherwise stop for that omic.
2. **Centring vector.** For each sample j, s_j = the median of the **observed (non-missing) log2 values of N in column j** (all features present in N, `na.rm = TRUE`; missing values do not enter and are not imputed). A sample with no observed values stops the unit. The median is of the matrix at the normalisation step (where loess would act), not of D.
3. **Centred matrix.** D_c[i, j] = D[i, j] - s_j for every observed cell; missing cells stay missing. (Whether to add back the grand median is irrelevant for the fold change; it is not added.)
4. **The refit.** The app's DA model is refitted on a matrix by `limma::lmFit(matrix, design)`, `limma::contrasts.fit` and `limma::eBayes` with the `trend` and `robust` values and the treat setting (lfc cutoff 0) that the none unit's settings record shows the app used, with the design matrix, group columns and contrast `ICU_vs_nonICU = groupICU - groupnonICU` of that unit (formula `~ 0 + group`, 100 samples), the p-values then adjusted by Benjamini-Hochberg within the omic (the frozen rule). The refit function is the one function `k450_refit_da(matrix, record)`; it is applied to D (the **control**) and to D_c (**arm M**). It is not the KIT-447 `k447_refit_icu` (which refits the authors' model with covariates and is a different model); it uses the same limma calls as the app's DA step, read on the runner from the unit's record and the package's DA engine (`R/func_metab_da_core_engine.R` and its proteomics and lipidomics counterparts), and is written once in the harness.
5. **Control (stop rule).** The refit on D must reproduce the none unit's DA table: same set of tested features; maximum absolute difference of `log2fc` at most 1e-6; of `-log10 p` at most 1e-6; of BH-adjusted p (frozen rule) at most 1e-6; the same higher, lower and called counts under BH. **If the control fails for an omic, that omic is stopped, its arm M tables are not written and no reading is made; the refit code is a mechanics matter under VAL-54 only if no arm M result existed.** The protein unit runs first; if its control fails the other omics are not run.
6. **Arm M tables.** The arm M refit table on D_c is passed to `k450_measures` (counted baseline from the counted table, none table from the unit) as arm label `median`; the same measures as in B and C are produced (M4 below). The app's own call (`called_own`) is not produced for arm M (the refit is not the app's step); BH calls only. The comparators T1, T3, TB (proteins), TB0 (lipids, metabolites) are as in the ticket.

### M3. Reused code and the declared changes

Reused unchanged: `lib447.R`, `schema.tsv` at `14dd18873`; `lib450.R` (including `k450_measures`), `main.R`, `fetch-omes.sh`, `selftest450.R`'s existing fixtures, the workflow's job C steps (fetch of the counted tables with the zip and table sha256 checks; guard; upload rules of ticket 5.3), the patch's `nonorm` arm.
Declared changes (harness only; nothing under `R/`):
1. `run-job-450.patch`: for the none unit, also copy N and D (log2 matrices, rows and columns named) to the runner-private folder `KIT450_PRIVATE`, never to the upload folder. No other kind changes.
2. New `median450.R` (steps 1 to 6 of M2, `k450_refit_da`, the per-sample summary) and a call to it in job C after each none unit.
3. Workflow job C: units are the three none units only (**no shipped-arm control unit**: C0 held at these pins with every difference 0; the control of M2.5 replaces it); the fail-fast test of the first unit is its completion plus the rendered input `none` and (proteins) kernel method `none`; for lipids and metabolites the `kernel_method` field is not written (R2) and is not a stop, the matrix equality stands in for it.
4. `schema450.tsv`: arm value `median`; typed fields for the per-sample summary of M4. `selftest450.R`: fixtures with a known answer for the centring (a planted per-sample shift is removed, missing cells stay missing), for the refit (equal to `lm` on a small planted matrix) and for the control rule.
All changed files and the patch are hashed at the first push `"mode":"none"` (check job only; the self-test runs there), written to the ticket (R4), and only then dispatched, after the coordinator confirms the ledger row.

### M4. Observables (the same as B and C, per omic)

On the arm M table, with ticket sections 3 and 4: M1 calls by direction (BH) and counts against T1, T3, TB and TB0; M2 and M3 offset against TB (proteins) or TB0 (lipids and metabolites) with its decile profile P1 on the declared abundance axis (cells with n below 5 are NA), its nominal interval and Spearman with abundance; M4 direction-split overlap (T1, T3) including the lipid classes; M5 Spearman with T1, T3, TB and the undivided overlap; **the per-decile shift, counted minus arm M, profile P2** (over the features tested in both, n per decile) and, beside it, the per-decile shift **arm M minus none, P3** (the shift of the centring itself). For the per-sample summary on the runner: s_j (min, median, max over samples), the number of samples, the number of features, the share of missing cells in N. The profiles of the none arm against the counted run (counted minus none per decile) are those of R2 and the results audit and are not recomputed.

### M5. Instrument and construction check

Instrument stops: the pins and counted-table sha256 checks as in ticket 5.5; the settings and sample set of the none unit equal the counted unit's (sample set hash `f4e3b666...46b20d`) as in 5.4; the control of M2.5. Construction check (reported, no reading changes with it): a median centring moves every fold change by the same amount in every sample's group mean difference, apart from features with missing cells; P3's range over the deciles (max minus min) is expected to be at most 0.05. A larger range is printed and labelled "not near constant"; it does not change the readings below.

### M6. Prediction rules and readings (fixed now; counts are BH calls within the omic)

Reference points: proteins, higher-in-ICU calls counted 56 and none 105 (gap 49); T3 `found_by_ours` (higher) counted 0.447 and none 0.755 (gap 0.308). Lipids, calls counted 303 and none 240 (gap 63). Each band is within 30% of the gap from an end: 14 calls (49), 19 calls (63), 0.09 (0.308). Rule V of rev 1 is dropped.

Proteins (primary: higher-in-ICU count H under arm M; secondary: T3 `found_by_ours` for higher, F):

| Primary H | Secondary F | Reading |
|---|---|---|
| 70 or fewer | 0.54 or lower | **Any between-sample normalisation drives the shortfall**: a constant per-sample shift also lowers the ICU "higher" calls. |
| 91 or more | 0.66 or higher | **Intensity-dependent normalisation drives it**: a constant shift leaves the calls near the none arm; the shortfall is specific to the abundance-dependent shape of the loess shift. |
| 71 to 90 | any | Indeterminate. No cause named between the two. |
| 70 or fewer with F above 0.54, or 91 or more with F below 0.66 | | Indeterminate (primary and secondary disagree). |

Lipids (calls L; no secondary; the counted run has more calls than none, so the direction is reversed against proteins):

| Calls L under arm M | Reading |
|---|---|
| 284 or more | Any between-sample normalisation raises the call count: the excess comes with a constant shift too. |
| 259 or fewer | The excess depends on the intensity-dependent shape of the loess shift; arm M stays near none. |
| 260 to 283 | Indeterminate. |

Metabolites: counted 32 and none 30 differ by two calls, so the calls cannot separate the two cases: **no reading from the call count**, whatever arm M gives (it is reported with counted and none). P1, P2 and P3 are reported and nothing more.

Limits written now:
- A reading in the first row of either table says "a constant per-sample median shift does the same", not "every normaliser does". Quantile and the app's `scale` are not tested.
- The tables name which normalisation shape moves the calls, not which call set is right, and say nothing about false discoveries. The "must not draw" statements 1 to 4 of ticket section 7 apply unchanged. The proteins' ICU shortfall is described for this cohort, contrast and build only; no recommendation on the default, which is the owner's decision.
- The median is taken over observed cells of the normalisation-step matrix; features with many missing cells make the shift differ slightly from constant for them (M5).
- A result in an indeterminate band is reported as such and is not read toward either side. One cohort, one run.

### M7. Budget and attempts

- **Runner-hour ceiling 1.0 rh** (API sum of every job of every run dispatched or started by my pushes for this arm, failed, cancelled and Module CI included): first push (settings and check) about 0.15 h, plus the prefetch (about 0.2 h) only if the input cache was evicted; the three none units with their refits about 0.3 to 0.4 h (C took 21 min for six units). Expected 0.5 to 0.7 h. Hard cap: job limit 45 min; a dispatch that would carry the sum above 1.0 is cut to the remainder, and with under 0.4 h left I stop and ask. Inside VAL-1136's "about 1 rh"; it does not draw on the ticket's 2.5 rh.
- Attempts: one. A valid result is final and never rerun.
- **VAL-54** as in ticket section 8: a script or test mechanics failure with no result may be fixed and rerun under the four conditions (no result existed; the fix and its reason stated before the rerun; no expected value, threshold, comparison or stop rule changes; recorded with the pin of the changed file), at most three times, inside the ceiling. A control failure (M2.5) is a mechanics failure only while no arm M result exists. A result keeps one correction only for a defect found in it, with a prediction written before the dispatch and both versions reported; none planned. Any analysis added after the results are read is labelled "added after the results were seen" and needs the coordinator's go.

### M8. Outputs and data rules

Aggregate, schema-typed tables only, through the existing writer and guard (VAL-1114): `b_calls`, `b_offset`, `b_offset_decile`, `b_direction`, `b_spearman`, `b_overlap`, `b_class_share` and `c_shift` for arm `median`, the control result of M2.5 as typed fields in `instrument_c`, the per-sample summary of M4, `instrument_c_settings`, `sessionInfo.txt`, `stage-log.txt`. Per-feature data, DA tables and matrices (N, D, D_c) stay on the runner; no KC data is read; nothing runs on the laptop; commits as `150747071+Bucket-Chemist@users.noreply.github.com` with no AI attribution lines; only `kit-450` is pushed; no `git stash`; the runner is polled at 120 s or slower; artifact retention 7 days.

### M9. Report back and next step

The M6 tables as written, the control result per omic, calls and offsets beside the counted and none figures, P1 to P3, runner-hours by job against 1.0, the settings record, and the limits of M6, by SendMessage to the coordinator. A Fable results audit follows. The ticket's holds stay: `origin/kit-442` and artifact 16987820377 until the audit accepts.

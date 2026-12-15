# KIT-166 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-166, ticket revision 1.11, snapshot `ticket-snapshot.md` (SHA-256 `d39fd3d62e4224aecc6aaec66e583ee1eea8a09dafe91b13991a28b7d4dd5425`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-298) runs every RUV option of the metabolomics route as its own journey on sets of this ticket's data (Quartet T-L4, OMIX002260), in two designs per set. Design A (no technical replicates declared): legacy Automatic, legacy Manual (rendered 5 percent, k 2), `groups_all_features`, `supplied_controls` (the eleven external controls, identifiers taken from the pre-RUV state), `first_pass_nulls` and `none`. Design B (the three runs of a material in a batch declared technical replicates of a batch-level unit): `technical_replicates` and `none`. The sets are `tl4_a15` (this ticket's A15: all 15 batches, 180 runs), the batch-confounded constructed designs `tl4_c0` and `tl4_c2` (this ticket's C(s, i) at s = 0 and 2, i = 1 to 10, 48 runs each; 20 sets) and `tl4_h` (this ticket's ten disjoint 7 + 7 batch splits H1a/b to H10a/b, 20 half-units of 84 runs, design A only). It does not run the fifteen leave-one-batch-out sets L1 to L15, the 105 K sets, the batch sets B1 to B22, the lifecycle sets Z168 and Z156, C at s = 4, or any baseline arm (`baseline_deposited`, `baseline_centred`, `baseline_batch`, `baseline_offset1`, `published_ratio`).

On those option runs it computes, per option, set and contrast (KIT-295 6.4, taken from this ticket's truth, 4.5, unchanged): the truth accuracy against the T-ratio reference (reference entries, with theta = sign(v) log2 abs(v) from Tables S3 to S5 of Additional file 2) and the T-spike truth (the eleven controls, expected ratio 0): the count of false calls among the eleven controls, the count of wrong-sign calls among reference entries, the true positive rate over the reference entries tested by `none` of the same design, and the bias and root mean square error of the log2 fold change over reference entries and over controls; the correlation, rank correlation and concordance coefficient of fold changes between the paired halves of each `tl4_h` split (cross-batch reproducibility) and between constructed draws; the within-group standard deviation and mean pairwise correlation of the triplets (technical-replicate agreement); p-value histograms and pi0; relative log expression and local inverse Simpson's index; and the separation of the groups in the first principal components (PCA separation) with its companions. It records the counts of calls, the number of keys tested, k and the control share of each option, and the runs each option retained after the correlation filter.

**This includes quantities this ticket's verdicts and secondary analyses judge.** The ticket reads, for `ruv_off`, `ruv_legacy` and `ruv_calibrated` (and `ruv_standards` on L1), the Pearson correlation (RC) and median absolute error (MAE) of the log2 fold changes against theta (Q1), the slope through the origin and the shift (Q2), the recall of reference entries (Q3), the control magnitudes (Q3s), the split-half agreement of the paired halves (Q6) and the per-design behaviour under constructed confounding at s = 0, 2 and 4 (Q8). The stage's bias, root mean square error, correlation and concordance are not the same statistics (means and root mean squares, not a median absolute error and a difference from a comparator; no jackknife over batches; no comparator; no margin), but they are computed from the same DA tables of the same arms (the stage's `none`, legacy Automatic and `groups_all_features` are the ticket's `ruv_off`, `ruv_legacy` and `ruv_calibrated`, and `supplied_controls` is the ticket's `ruv_standards`) on the same runs and against the same truth for the H splits and the C designs, and on all 180 runs for `tl4_a15` (not a leave-one-batch-out set), so they bear on Q1, Q2, Q3s, Q6 and Q8, and through them on the expectation stated in advance (5.3: every workflow arm fails the median-absolute-error condition against `baseline_deposited` and passes against `baseline_centred`). The stage's options run through its own runner and not through this ticket's counted run. The stage's design B has no counterpart in the ticket's arms except `ruv_off_batchrep` (one sensitivity arm on L1).

What was known of this data set before this record: the ticket's own disclosure (4.8) records what its first author saw before any declaration: the value distribution of T-L4 (calibrated concentrations, 62.6 percent below 10; F8), the log2 ratios of the controls to D6 in three batches (F7; which three was not recorded), the per-laboratory run and metabolite counts and the 89 metabolites complete in T-L4 (F3), the triplet pattern of file sizes and metabolite sets from which the batch membership ceiling(NN / 3) was inferred (F9) and the name-match counts. The CC BY tables and MetQC's public data files were read for F5, F5b and F10b (published per-batch SNR and RC of T-L4). No arm, baseline or test was run and nothing was compared with the reference. No fold change, error or call count of any arm on these tables had been computed before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-166, retrieved 2026-11-23) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs. The archive `OMIX002260-02.zip` is not redistributable (no licence stated; `not_permitted`); no feature-level table derived from it leaves a runner job.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `metabolomics_quartet_OMIX002260` | `OMIX002260-02.zip` | `omix_zip` | 593,884 | `bbb7d5782a2d0b33baf5d4330b47c58d9e9752c66a7507297778897609c0385c` |
| `metabolomics_quartet_OMIX002260` | `13059_2024_3168_MOESM2_ESM.xlsx` | `zhang_af2` | 20,848 | `23887b15d4bb0f78fbd658e9241bfc61040dbc24ac6e145938014b13ee25a820` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `MetReference.rda` | `metqc_metreference` | 1,692 | `34e884c470236edcd850c4aad3baa11bdcf06c6a0ab772a394cfa09d32e1e59d` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `HistoricalData.rda` | `metqc_historical` | 1,516 | `778b5eaaaec4c01716f301c0cdd9fc0896e75052fafbc66465a2da90eaa9edbd` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `MetInfo.rda` | `metqc_metinfo` | 15,320 | `7e19f3f254d906585063cd7e4c36b132376e9d699d5828f50be79a9d47407a7d` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `multibatches_metadata.rda` | `metqc_multibatch` | 820 | `0cef2dd5dbf93be5d5740b45e80844c4f667e576e8023be62c797e7bf916529b` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `SpikeinRatios.rda` | `metqc_spikein` | 348 | `d0d6e84af794d11e8cb04d9cf0d65e81420f55b999456dae51d9a20fdbfa4e33` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `sample_data.rda` | `metqc_sample_data` | 35,936 | `21c0bd9404881b34f56617739ef6fdb92ef898e34862dd4e8546498e98ccb735` |
| `metabolomics_quartet_OMIX002260/quartet-metqc-report_3cc61071` | `sample_metadata.rda` | `metqc_sample_metadata` | 332 | `e21268eed5439b3dbf464d72eaae7631d37acbf7459bf54d914ef743a5d7c560` |

Also in the manifest for this ticket and not inputs of the stage: `DESCRIPTION` (407 bytes, `936543d8476245e0e881893cb58e13c37987cfa2a8f4bfdb8143fa0bb585c709`); `LICENSE.md` (14,199 bytes, `721c2da257578bace3332b14d8ea06643d7d26753e7ef25a837b4e904edc0bf5`); `multibatches_rawdata.rda` (97,632 bytes, `50351ec725247ddc50321d4a87151b8520296ca91c268c34db7136550818ecc3`); `ST004504_AN007551_Results.txt` (11,202 bytes, `f1c018b43d376438566f689c3fc86d32a647c91291fa09c92659ad42ece3f73e`). MetQC's R files `CountSNR.R`, `CountRC.R` and `MapIDs.R` (ticket 4.1) have no manifest row and are recorded in the ticket's record phase. The per-member list of the archive (264 members with size and SHA-256) is written by the record phase; the archive's SHA-256 pins every member.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.02 in correlation, 0.05 log2 in median absolute error), the delete-one-batch jackknife and its multiplier, the comparators, the "all 15 sets" rule, the compound members, the three outcomes "no worse", "harm shown" and "inconclusive", or its expectations, and forms no interval for this ticket. It reports no statement of the ticket and says that no method passes or fails (KIT-295 12 criterion 6; KIT-298 1). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"Fold-change errors, control false-call counts and between-half agreement of each RUV option on constructed and split designs of the deposited Quartet metabolite tables (one laboratory's targeted panel, 15 batches) were computed against the published ratio reference and the spiked controls in a real-data stage that ran before the validation protocol for this data set was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim (KIT-161 limits IonStar to non-inferiority) is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-166 that code is `score-k166.R`, `plot-pca-k166.R` and `coverage-k166.R` (ticket 7.1) and the ticket tests `tests/testthat/test-k166-*.R` (ticket 10): none exists at this commit. The preparation (`prepare.R`, `inputs.tsv`) is not scoring code and is pinned by the freeze (7.0 item 3).

## Seen during the lifecycle (added 2026-12-02, before any counted run)

- The lifecycle (requests L-metab to L-metab-4) ran the route on the lifecycle-only set `Z168` (not a counted unit). One value of the first RUV factor W of one sample of `Z168` was printed in an agent's local console while reading a request's record. W is not a declared measure of this stage or of the KIT-166 verdicts, and `Z168` is not a counted unit; the committed lifecycle records carry no W values.

# KIT-163 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-163, ticket revision 1.10, snapshot `ticket-snapshot.md` (SHA-256 `dab510da6f3fd2a9d609b1949e51fc3c64f0ea6650a27386df735fe683656c10`), rules in `frozen-rules.md`. KIT-164 (the confounded-design test of the Quartet RNA counts) has its own freeze and pre-look; the Quartet count preparation it sources is the one beside this file.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-297) runs every RUV option of the transcriptomics route as its own journey: legacy Automatic, legacy Manual (percentage 10, k 2), `groups_all_features`, `first_pass_nulls`, `none`, and `supplied_controls` only where ERCC rows exist (the Quartet and Schurch count tables, counted at preparation; SEQC's ratio-1 subgroup only if gate F-S passes, and no ExFold table is an input here). The sets are those of KIT-297 3.2 to 3.4, prepared by `prepare.R` beside this file: `quartet_bal` (all 21 batches, donors D5 and D6, 126 libraries), `quartet_pairs` (the two-batch cross pair of each of four classes, the donors D5, F7 and M8 against D6: 12 units), `quartet_batch` (each of the 21 batches alone, D5 against D6, 3 against 3: 21 units), the six SEQC sites (samples A to D, libraries 1 to 4, lanes summed through `tech_rep_group`), `schurch_full` (42 WT against 44 Snf2) and `schurch_n6` (ten 6-against-6 draws). It does not run the ticket's 210 Quartet pairs, its SEQC library-5, A-and-B-only and A-versus-A runs, the Rapaport set, the yeast draws at n = 3 and 12, or the 100 draws.

On those option runs it computes, per option, set and contrast (KIT-295 6.4, taken from this ticket's truth, 5.2, unchanged): the true positive rate at the app's own call rule and the bias and root mean square error of the log2 fold change against the Quartet reference (`meanlogFC` of the v0.2.4 table over the reference genes; no false discovery proportion is computed, the reference holds no confirmed nulls), the fold-change error against the qPCR log ratio in the centred frame of 5.2 (TaqMan and PrimePCR), and the false discovery proportion, true positive rate and fold-change error against the Schurch gold standard (hold-out for the draws). It also computes reproducibility across Quartet batches, p-value calibration and PCA separation, which have no counterpart among this ticket's verdicts.

**This includes quantities this ticket's verdicts judge, on batches and libraries the verdicts use.** The ticket's verdicts read, for the arms `legacy`, `calibrated` and `ruv_off` on the primary set of eight (or five) Quartet batches that no source marks as used to build the reference: the Pearson correlation of the log2 fold change with `meanlogFC` (Q-RC), the Matthews correlation over reference DEGs (Q-MCC), the coverage of the reference genes (Q-cov), the slope guard (Q-slope), with RMSE reported (Q-RMSE); on the six SEQC sites the correlation, the centred RMSD and the slope against TaqMan (S-r, S-rmsd, S-slope), the titration order and the A-versus-A null rate; on the yeast draws the sensitivity and false discovery proportion at n = 3 (Y-TPR, Y-FDP, and the same at n = 6 as key secondaries). The stage's bias, RMSE and true positive rate are not the same statistics (means and root mean squares, not correlations, slopes or medians; no pairwise intersection with `published` or `baseline`; no matched BH rule), but they are computed from the same DA tables of the same arms on the same libraries and against the same truth, so they bear on Q-RC, Q-RMSE, S-rmsd and Y-TPR. The stage's `quartet_batch` and `quartet_bal` units include every batch of the ticket's primary and sensitivity sets (the eight "Low quality" batches and the five no source marks), so the look is not confined to batches outside the verdict set. The stage's options legacy Automatic, `groups_all_features` and `none` are the ticket's `legacy`, `calibrated` and `ruv_off`, on different units (the stage's 21 single-batch units and pair units are not the ticket's Q1 and Q2 units), run through the stage's own runner and not through this ticket's counted run; the stage runs no `published`, `baseline`, `baseline_swap`, `baseline_raw`, `ratio` or `oracle` arm.

What was known of these data sets before this record: the ticket records counts read from the deposits' headers and small files (1.2: the 252 library names and 21 batches, the integrality of 10,080 values of 40 rows of `OMIX002254-01.csv`, the reference table's gene and DEG counts, 1,863, 1,418 and 1,755 reference DEGs, the per-batch RC, SNR, MCC and quality labels of `ref_data_qc_value.csv`, the published Rapaport correlation 0.92 and RMSD 1.65, and the file sizes and first lines of the Schurch gold-standard files). The wild-type yeast counts were analysed before in KIT-125's null split (ledger VALR-091; the ticket says no setting here is chosen from those results, 1.2). No fold change, error, call count or correlation had been computed on the Quartet or SEQC count tables by any arm of this programme before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-163, retrieved 2026-11-23) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs. Bytes and hashes of `OMIX002254-01.csv` are the MANIFEST's: NGDC publishes no checksum (only the size can be checked at source) and the Schurch counts' hashes are from KIT-125's manifest.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `transcriptomics_quartet` | `OMIX002254-01.csv` | `counts` | 42,722,792 | `1ac780fac4e478a5d5f5681ca0c5f0bc614fc582c1bd2f4611e59a24cda18192` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `ref_data_fc_value.csv` | `ref_fc` | 1,643,556 | `7433b129ba32dc27b4505d778b74f2d72d04588cf692377c8eb3f6efba3c034a` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `ref_data_qc_value.csv` | `ref_qc` | 1,086 | `566d7b3de3e644e73db494ed475ba09f520c417c80cafb446c2d1a387db9b81c` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `config.R` | `published_code` | 7,787 | `29563827e2571055a7056bb6701045af0d20877aa2c84f32fb5530fbfd57b86b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `multiple_group_output.R` | `published_code_mg` | 9,989 | `8e0ef0632e5f1da9932d75eddd675ff22145ff9f48480597c99fbb57cbaf65c7` |
| `transcriptomics_seqc` | `seqc_1.46.0.tar.gz` | `seqc_tarball` | 187,800,085 | `f54700f7ef029225455f8f6c83bf0211d106f68dc9656ed9ab9d7f82b5cce7ea` |
| `transcriptomics_seqc` | `GSE56457_SEQC_qPCR_GEOSub.txt.gz` | `primepcr` | 3,401,302 | `bd33bc3bf1435128b64dd0cc208973e1ef2996bd2824403bde30d750d3468a06` |
| `transcriptomics_seqc` | `GSE49712_HTSeq.txt.gz` | `rapaport_counts` | 453,720 | `140d51760f31753e27f02e4f50dc7a2e88a80304a4fcb83cde08a2cfcc884f57` |
| `transcriptomics_schurch` | `WT_countdata.tar.gz` | `wt_counts` | 1,509,603 | `11b33cf3fb8bd9b7c229c81ec00f3ab502f61a1715d0f59821b9bc7a7eb625ac` |
| `transcriptomics_schurch` | `Snf2_countdata.tar.gz` | `snf2_counts` | 1,525,636 | `8cafcaa7052a760cbec9196605f1e588c58c76f772db064ace599c0bf07d727a` |
| `transcriptomics_schurch` | `exclude.lst` | `exclude` | 408 | `57d5e5a7512388b7df2255095b0cb0938438658256262e29b60cd12056214a5e` |
| `transcriptomics_schurch/full_rep_gold_standards_R3.2.2` | `edgeRglm_package_default.txt` | `gs_edgerglm` | 1,778,486 | `29cab2824405a7c6e3de636389d1564e7d243a19d4dfcd9b7a26ab2f21430287` |
| `transcriptomics_schurch/full_rep_gold_standards_R3.2.2` | `deseq2_package_default.txt` | `gs_deseq2` | 1,637,029 | `e07615e52d16035806dd88f7826e5211838519cb4928dc0d615124941135f6a8` |
| `transcriptomics_schurch/full_rep_gold_standards_R3.2.2` | `limma_package_default.txt` | `gs_limma` | 1,544,379 | `de8809b8ef41463ae26579962451537bf564d4a67767af75b0c3cb30dd95bba5` |

Not inputs of the stage: the Zenodo archives of the reference code (`YingYu12345-Quartet-RNA-reference-materials-v1.0.1.zip`, MANIFEST `b90e09b774785bf41422af233ea054c4a05fa4e8d74414f654e94325aa99d1be`; `chinese-quartet-quartet-rseqc-report-v0.2.3.zip`), the v0.2.3 reference files (ticket 4.1: not inputs), the other eight published gold-standard files, `exclude_badreps.lst` and the sample mapping of profDGE48, and the remaining files of the v0.2.4 report tag. The `seqc` tarball is pinned by its current Bioconductor URL here; the archive URL is the runner's to add (KIT-295 3.2 item 4). The ERCC ExFold annotation table is not a MANIFEST row and not an input.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.01 in RC, 0.03 in MCC, 0.05 in slope, +0.02 in the centred RMSD, 0.02 in TPR and FDP, and the key-secondary and RUV-family margins), levels (97.5 %, 98.33 %, 99.375 %), guards, controls (`baseline_swap`, `baseline_raw`), comparators, interval methods (`exact_median`, the labelled paired t, the jackknife), the choice of the eight or five primary batches (gate F2), refusal rules or decision rule, and forms no run-level interval for this ticket. It reports no outcome of any member, and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|
| 2026-12-03: `prepare.R` `taqmanTruth` reads the expression columns as `^[A-D][_.]?[1-4](_value)?$` (the deposit names them A1_value to D4_value; the detection columns A1_detection to D4_detection, levels A and P, were already matched) | The preparation's column pattern was an OPEN CHOICE (prepare.R, taqmanTruth); the deposited object has other names, found at the first real truth call by a names-only read of the public `taqman` object (column names, classes and the two detection labels; no value). The fix reads the same 16 columns as intended. | No: the change concerns column names only, read before any value of the table was seen; no run result of any option enters it. | `prepare.R` sha256 before `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`, after `b1feb92b452ee7765c7cbc22d22e0c2ae7154316e827b3a253490f448f77f3e6`; declared in the stage declaration section 5d. |

## (e) Methods sentence

"Fold-change errors, true positive rates and false discovery proportions of each RUV option on the deposited Quartet RNA reference-material counts (OMIX002254), the SEQC/MAQC-III site tables and the 48-replicate yeast counts of Schurch et al. were computed against the reference, qPCR and gold-standard truths in a real-data stage that ran before the validation protocol for these data sets was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim (KIT-161 limits IonStar to non-inferiority) is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-163 that code is `scoring-k163.R` and `tests/test-scoring-k163.R` (ticket 7.1, 9), `gates-k163.R`, `kernel-arms-k163.R`, `pca-k163.R`, `pca-figure-k163.R` and `tests/coverage-k163-snull.R` (section 5.9): none exists at this commit. `prepare.R` and `tests/test-prepare.R` beside this file are the preparation (KIT-295 4.5), pinned by SHA-256 in the freeze.

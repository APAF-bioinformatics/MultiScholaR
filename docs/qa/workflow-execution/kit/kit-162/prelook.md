# KIT-162 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-162, ticket revision 1.14, snapshot `ticket-snapshot.md` (SHA-256 `b35ff2f897bb59b616284ffd10442ee2643d250e01b4b689cd0e6eefffda00f1`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-296 3.3) runs every RUV option of the TMT route as its own journey on two sets built from this ticket's data. The set `tmt` is the ticket's design (6.2): five TMT10plex mixtures, 50 samples, groups `L0125`, `L05`, `L0667`, `L1`, `Norm`, the six pairwise contrasts (primary `L1 - L05`), the deposited PSM export rolled up to protein tables by the ticket's primary rule `R0` (5.1: no interference cut, the three technical runs of a mixture summed); its options are legacy Automatic, legacy Manual, `groups_all_features`, `supplied_controls` (the SILAC HeLa accessions without a `...ups` accession), `first_pass_nulls` and `none`. The set `tmt_tech` is KIT-296's 150-sample variant (RD-17): the three injections of each mixture kept as separate runs and declared technical replicates of their unit (mixture and channel), the roll-up rule applied per injection; its options are `technical_replicates` and `none`. The stage does not run the roll-up variants `R1-50`, `R2-30`, `R3-sn`, `R4-mp`, `R5-partial`, `R6-present` or `T1`, the five leave-one-mixture-out sets, the lifecycle units, `off-plexterm`, the plex baselines, the MSstatsTMT arm or any ticket baseline.

On those option runs it computes, per option and contrast (KIT-295 6.4.1, taken from this ticket's truth, 6.3, unchanged): the false discovery proportion and the true positive rate at the app's own call rule against the spike-in truth (every UPS1 protein positive with the log2 ratio of its weighed amounts, every other protein a null), the bias and root mean square error of the log2 fold change over positives and over nulls, and the counts of calls, the number of keys tested, k and the control share of each option. On `tmt_tech` it also computes the technical-replicate agreement of KIT-295 6.4.4.

**This includes quantities this ticket's verdicts judge.** The ticket's verdicts read, for the arms `legacy`, `calibrated` and `off` on `R0` (5.1, 6.5): P1, the normalised partial AUC to a false-positive rate of 0.01 of the ranking of the proteins by raw p on `L1 - L05` with every UPS key positive; G-cal, the share of HeLa keys with raw p below 0.05 pooled over the six contrasts, and its anticonservative reading; G-acc, the HeLa median bias (frame guard) and the median error on the unique UPS subset; and S1, TP, FP and FDP against species truth at each arm's own and at the matched rule. The stage's false discovery proportion, true positive rate, bias and root mean square error are not the same statistics (no pAUC, no run-level interval, no plex baseline, no leave-one-mixture-out unit), but they are computed from the same DA tables of the same three arms on the same roll-up and against the same truth, so they bear on P1, G-cal, G-acc and S1. The stage's options legacy Automatic, `groups_all_features` and `none` are the ticket's `legacy`, `calibrated` and `off` on the full `R0` set, run through the stage's own runner and not through this ticket's counted run.

What was known of this data set before this record: the ticket records its facts from the Zenodo and MassIVE listings and from a structural 6 % sample of the PSM file (14,481 rows: file names, label strings, interference and S/N medians, `Marked as` values, the counts of UPS rows with an empty master accession), and says the roll-up rule was informed only by that sample (2.1, line 47 of the snapshot; 6.8). It states that the planning expectation for the primary comparison is `inconclusive` (26.1, line 864). No protein table, fold change, error or call count of any arm on this data had been computed before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-162, retrieved 2026-11-23; Zenodo's own md5 was also checked) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `proteomics_tmt_PXD015258` | `spikein1_psms.txt` | `psms` | 238,789,699 | `205e2c627eba1df68207891b7877c8e2fc04451d5d54707bc089f6aed7302dd0` |
| `proteomics_tmt_PXD015258` | `spikein1_annotations.csv` | `annotation` | 12,981 | `6e9b0c5e434955a9661f4fd485eb6ee63f94cfbb0384e92c018f3b55c5c7db21` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `uniprot_HSapiens_80k_03_2024.fasta` | `fasta_human` | 39,618,553 | `d5b390263619717964a52029cb082d4bcbc6e9120320f14abc866fbbf497b993` |

Available in the manifest and not inputs of the stage by default (the licence shown for MSV000084264 is "none stated", so both are `not_permitted` until the ticket's gate F1 records one, 4.1; the preparation then builds the UPS entries of the workflow FASTA from the human FASTA, and the unique-UPS subset needs the ticket's marker or rule): `Sigma_UPS.fasta` (16,525 bytes, `ba8fe5d223828b4718e14dcb9ca792d117aa6d6baa6c91b5a66d7a43ced9d190`) and `UPS1_unique.fasta` (8,486 bytes, `59f24c08b95661fb9c45ddcf61463a811f211dd05d93f71636ead1097d9ca26e`). Also in the manifest, not used: `SpikeIn5mix_PD_annotation.csv` (12,981 bytes, the original of the annotation, same SHA-256 as the annotation above), the experimental-procedures PDF (358,878 bytes, `ce492d6732bfa2ca930d848ea9c608b4918ff96ef5bf733fc560586cd2188d5c`), the third-party reanalysis FASTA, and the files of the folder `RMSV000000265_byProteomeDiscoverer`, among them `ControlMixture_PD_MS3_proteinAbundance_byProteomeDiscoverer.csv` (48,931,698 bytes, `78f1a88562e18880182c4bfbbe8d10184c1f648575da1ceea33d9085e85533c7`): a Proteome Discoverer protein-level export. The stage does not read it. That a protein export exists bears on the ticket's own gate F0 (8.1), which is open (see the last section of `frozen-rules.md`); it does not change what the stage computes from the PSM export. The UniProt annotation cache of the ticket (4.1) does not exist yet: it is built by the ticket's record phase and has no hash here.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.125 on P1), limits (0.075 on the null rejection share, ±0.05 on the frame), levels (95 %, 97.5 %, 98.33 %), guards, the fixed sequence of the primary family, the coverage condition, the published family or the decision rule, and forms no run-level interval for this ticket. It reports no statement about P1 and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`. The one ticket rule the preparation enforces is the floor of 15 scored positives (6.3): a preparation refusal, not a verdict.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"Fold-change errors and false discovery proportions of each RUV option on the deposited PXD015258 TMT spike-in (five TMT10plex mixtures of UPS1 at four levels in a constant SILAC HeLa background), summarised to protein level from the deposited PSM export by a rule declared in the validation record, were computed against the weighed spike-in truth in a real-data stage that ran before the validation protocol for this data set was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim (KIT-161 limits IonStar to non-inferiority) is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-162 that code is `score-k162.R`, `published-k162.R`, `tests/test-score-k162.R` and `tests/coverage-k162-wr.R` (ticket 9, 11; the regime `k162-wr`, 5.2): none exists at this commit.

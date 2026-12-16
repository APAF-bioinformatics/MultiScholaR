# KIT-161 disclosed pre-look of the real-data RUV stage (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-161, ticket revision 1.12, snapshot `ticket-snapshot.md` (SHA-256 `81688a93602f0c8ac0c4eb1a2eabf383c99c05b986386719301620a6e9b478c8`), rules in `frozen-rules.md`.

**This ticket already has its own earlier disclosed pre-look, and this stage's look is additional to it.** The ticket's 2.3 (snapshot lines 67 to 91) records that on 2026-11-23 the research agent computed summary fold changes on the `NoPip` IonStar file (MBR off) before the protocol was fixed, lists the choices made after that look and requires its own record (`prelook.R`, run in phase `pre` on `NoPip`, and a committed record) before the ticket's lifecycle declaration. That earlier look and its handling stand unchanged. The stage's look below is a second, separate one: it is made on a different IonStar file (`Pip1`, MBR on, the ticket's primary data set `ion1`, which the ticket says was never opened, line 62), on the Cox table (of which only counts were taken before, line 69), and on the output of the app's RUV options rather than on the input quantities. The ticket's own `prelook.md` of 2.3 item 1 will need another file name, because this file already holds the name `prelook.md` in this folder (KIT-295 7.3); which name is for the ticket's own declaration to settle.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-296 3.2) runs every RUV option the label-free route offers (legacy Automatic, legacy Manual, `groups_all_features`, `supplied_controls` with the human proteins as the constant background, `first_pass_nulls`, `none`) as its own journey on two units of this ticket's data, the full sets only:

- `cox`: PXD000279 `proteinGroups.txt`, 6 runs (H1 to H3 against L1 to L3), one contrast H against L; route `prot_lfq`.
- `ion1`: PXD057758 `IonQuant_Normed_Pip1/combined_protein.tsv`, 20 runs (A to E, four each), all ten pairwise contrasts, primary E against A; route `prot_lfq_fragpipe`.

It does not run `ion0` (`NoPip`), the leave-one-slot-out sets, the split halves, the lifecycle units, the two baselines or the `published` arm, and it does not run `technical_replicates` (not applicable, KIT-295 3.3 item 1).

On those option runs it computes, per option and contrast (KIT-295 6.4.1, taken from this ticket's truth, 5.3, unchanged): the false discovery proportion and the true positive rate at the app's own call rule against the species truth (E. coli positives with log2 ratios per 5.3, human null), and the bias and root mean square error of the log2 fold change over positives and over nulls, in this ticket's frame. On IonStar the share truth and the fold truth are reported side by side (the total-protein frame of 5.3.1 is not computed); on Cox the human-constant reading. It also records the counts of calls, the number of keys tested and the k and control share of each option, and the PCA, silhouette, partial R-squared and other measures of KIT-295 section 6, which this ticket's verdicts do not use.

**This includes quantities this ticket's verdicts judge.** The ticket's verdicts read, for the arms `legacy`, `calibrated` and `off` on `ion1`: the median absolute error of the E. coli log2 fold change at E against A under both truths (P1), the human median error (G-frame), the frame-free error (G-FF), the slope of the per-contrast E. coli medians on the truth (G-slope), and the false discovery proportion among the constant species at the app's own rule and at the matched BH rule (G-cal, rule 5). The stage's bias, RMSE and false discovery proportion are not the same statistics (means and root mean squares, not medians; no pairwise intersection with a baseline; no BH-matched rule; no slope over ten contrasts), but they are computed from the same DA tables of the same arms on the same runs and against the same truth, so they bear on P1, G-frame, G-FF, G-slope and G-cal. The stage's options `legacy Automatic`, `groups_all_features` and `none` are the ticket's `legacy`, `calibrated` and `off` on the full `ion1` and `cox` sets, but run through the stage's own runner and not through this ticket's counted run; the stage runs no baseline (`baseline-asis`, `baseline-centred`).

What was known of this data before this record: from the ticket (2.1, 2.2, 2.3) the counts read from the Cox and IonStar tables (groups, species, flags, rows), the summary E. coli and human median ratios on the `NoPip` file and the inference, not a measurement, that the search tools' E. coli ratios overshoot the truth and that cyclic loess and median centring shift the frame (2.4, 5.3.4). For Cox only counts were taken (2.3, line 69). **No ratio, error or call count on the `Pip1` file, and none on any RUV option of either data set, had been computed before this record.**

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-161, retrieved 2026-11-23; PRIDE publishes no checksum) and of `inputs.tsv` and the `members-*.tsv` files beside this file; the runner refuses a file or member whose SHA-256 differs. The IonStar archive is not downloaded whole by the stage: the runner reads the members by HTTP Range request and checks each against its hash.

| Folder | File (role) | Use | Bytes | SHA-256 |
|---|---|---|---|---|
| `proteomics_lfq_maxquant_PXD000279` | `proteomebenchmark.zip` (cox_zip) | archive (the Cox set is read from its members) | 38,428,469 | `557a66cc71a1be36b6666a602cfecb2b8868dcf23069816cb764b84af7d7133c` |
| `proteomics_lfq_maxquant_PXD000279` | `proteinGroups.txt` (cox_zip member `proteinGroups.txt`) | input of the stage (set `cox`) | 27,782,803 | `d245d4dc5b7ccc1a75eb21d36d89ed3fd1ace01ca858bd8eef9d65e3cc1411ea` |
| `proteomics_lfq_maxquant_PXD000279` | `parameters.txt` (cox_zip member `parameters.txt`) | record only | 1,878 | `6f2e5162823e18b7e69c2d95323ba6c6907d6092f76d4a5a715ef26c5b005b23` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `IonStar_Results-FragPipe.zip` (ionstar_zip) | archive (read by HTTP Range, members only; not downloaded whole) | 4,002,184,189 | `55a88c70638be55d756a4d0bf631af329c1d180cbcd93773ad43af0f39edd416` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `combined_protein.tsv` (ionstar_zip member `IonQuant_Normed_Pip1/combined_protein.tsv`) | input of the stage (set `ion1`) | 4,095,566 | `9740f054e730259e1e0320a734845f2e228dc834bea5f6d34e8b83dfbf5da690` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `experiment_annotation.tsv` (ionstar_zip member `IonQuant_Normed_Pip1/experiment_annotation.tsv`) | input of the stage (design of `ion1`) | 2,244 | `299e9c12cb8897b86d8c7fab39622ce9e2ec66b034434e3721a66f33da2eaf06` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `uniprot_HSapiens_80k_03_2024.fasta` (fasta_human) | input of the stage (workflow FASTA, human first) | 39,618,553 | `d5b390263619717964a52029cb082d4bcbc6e9120320f14abc866fbbf497b993` |
| `proteomics_lfq_fragpipe_ionstar_PXD057758` | `uniprot_Ecoli_4k_03_2024.fasta` (fasta_ecoli) | input of the stage (workflow FASTA, E. coli second) | 1,890,953 | `09b57d4dc9c360cdc611153f6bf8d31117b693f66217097212bb5d1fd7bf2880` |

`IonQuant_Normed_NoPip/combined_protein.tsv` (3,836,981 bytes, MANIFEST `71c0cc526b4608cbf000d567bb8ba98c3d7615806c520bee8cb82a6d825aee5b`, the file the ticket's earlier look read) and the other members of the archive are not inputs of the stage. The UniProt annotation cache of the ticket (4.1) does not exist yet: it is built by the ticket's record phase R0 and has no hash here; the stage's own annotation rule is the runner's.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.05 log2 on P1 and G-FF, with sensitivity at 0.025 and 0.10; G-frame inside plus or minus 0.05; 0.05 in slope; 0.02 on the false discovery difference, 0.07 for "consistent with nominal"), levels (97.5 %, 99.17 %, 95 %), the 90 % coverage precondition and 300-key floor, guards, the two baselines, the two-truth rule, the coverage condition, the outcome table or the decision rule, and forms no run-level interval for this ticket. It reports no "no worse", "match" or "better" statement and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`; on IonStar they remain limited to "no worse" under both truths and both baselines (ticket 2.3 item 4, line 88).

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"Fold-change errors and false discovery proportions of each RUV option on the deposited MaxQuant table of the Cox benchmark (PXD000279) and the deposited FragPipe table of the IonStar benchmark (PXD057758, match-between-runs on) were computed against the mixing truth in a real-data stage that ran before the validation protocol for these data sets was applied to its counted run; this look is additional to the earlier look at the IonStar table without match-between-runs, disclosed in the validation record; the choices made after either look are listed in the validation record, conclusions on IonStar are limited to non-inferiority under both readings of the mixing design and both comparators, and no verdict rule or margin of the validation was applied to the stage's results."

This sentence has the form of KIT-161's (its 2.3 item 5) and repeats that ticket's own limitation of IonStar to non-inferiority; it adds no restriction of the claim and removes none. Whether the additional look limits the claim further is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-161 that code is `score-k161.R` and `tests/test-score-k161.R` (ticket 8, 10), `prelook.R` (ticket 2.3, 8.1 R0) and `tests/test-coverage-k161.R` (ticket 10): none exists at this commit.

# KIT-160 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-160, ticket revision 1.11, snapshot `ticket-snapshot.md` (SHA-256 `1ac64689c6058849fb0a5a9fe7b2f2a92f138e1dff918e8f3ffd25739c618dae`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-296 3.1) runs every RUV option of the DIA route (legacy Automatic, legacy Manual, `groups_all_features`, `supplied_controls` with the E. coli groups, `first_pass_nulls`, `none`) and of the DIA with limpa route (legacy covariates, legacy correction, `groups_all_features`, `supplied_controls`, `first_pass_nulls`, `none`) as its own journey on one unit of this ticket's data: the unit `p15` (200 SPD, 15 ng, mixes H1E-B, H1E-C, H1E-D, H1E-E; 16 runs; contrasts the six pairwise, primary E against C), the full 16-run set only. It does not run the 3 ng and 0.75 ng sets, `p15ce`, `vbg`, the lifecycle runs or the four leave-one-slot-out sets.

On those option runs it computes, per option and contrast (KIT-295 6.4.1, taken from this ticket's truth, 5.3, unchanged): the false discovery proportion and the true positive rate at the app's own call rule against the species truth (yeast positives with the weighed log2 ratios, E. coli and human null), and the bias and root mean square error of the log2 fold change over positives and over nulls, in this ticket's frame. It also records the counts of calls, the number of keys tested and the k and control share of each option.

**This includes quantities this ticket's verdicts judge.** The ticket's verdicts read, for the arms `D-legacy`, `D-calibrated`, `D-off`, `L-legacy`, `L-calibrated` and `L-off` on `p15`: the median absolute error of the yeast log2 fold change at E against C (P1), the median error of human and E. coli keys (G-frame), the slope of the yeast medians on the weighed values (G-slope), the frame-free error (G-FF), and the false discovery proportion among the constant species at the app's own rule and at the matched BH rule (G-cal; statement B and statement C). The stage's bias, RMSE and false discovery proportion are not the same statistics (means and root mean squares, not medians; no pairwise intersection with a baseline; no BH-matched rule), but they are computed from the same DA tables of the same arms on the same runs and against the same truth, so they bear on P1, G-frame and G-cal. The stage's options `legacy Automatic`, `groups_all_features` and `none` are the ticket's `D-legacy`, `D-calibrated` and `D-off` (and `L-legacy`, `L-calibrated`, `L-off`) on the full `p15` set, but run through the stage's own runner and not through this ticket's counted run; the stage runs no baseline (`baseline-asis`, `baseline-centred`).

What was known of this data set before this record: the ticket records counts read from the DIA-NN log and the parquet footer (2.1: runs, identifications per run and per mix, protein groups at global q 0.01), and an inference, not a measurement, that a median over all protein groups is not centred on the constant species, of the order of 0.2 to 0.4 log2 between an E and a C run (5.5.4, line 262 of the snapshot). No fold change, error or call count on this report had been computed before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-160, retrieved 2026-11-23; PRIDE publishes no checksum) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| 2026-12-02: the SHA-256 of `ultra-lfq-all-legacy.parquet` is bound to 957e1400...faf0 (the value the laptop copy recorded on 2026-11-23, 9c2dc72b...cbc, is withdrawn) | A data-binding correction, not a choice of the analysis: two independent clean, non-resumed runner downloads (runs 46645478668 and 46654073715) give 957e1400...faf0 with the declared size and the Parquet magic at both ends; the laptop copy differs from them in one 64 MiB chunk (index 16) of 19, as expected from a damaged resumed download (the README records that PRIDE dropped connections) | No: made before any KIT-160 result, on file bytes only | Dated pin row in `kit-295/step-p-pins.tsv`; `inputs.tsv` corrected; MANIFEST row and README note updated; ledger row (placeholder) |
| `proteomics_dia_PXD055981` | `ultra-lfq-all-legacy.parquet` | `diann_report` | 1,229,341,213 | `957e14005db3fe386d5244bede20202558340935402baf56600b0531fc68faf0 (corrected 2026-12-02, see (d); the committed value was 9c2dc72b918fd4be0c57c1cb5409b4371fa226a4f5b2a0ebba7feb0973cb8cbc)` |
| `proteomics_dia_PXD055981` | `ultra-lfq-all-legacy.log.txt` | `diann_log` | 300,134 | `28737b0f12279c45a46f488ae22ea67c2cfd3259c1b2c06bb26a0b7d9da82cc8` |
| `proteomics_dia_PXD055981` | `Experiment_design.xlsx` | `design_sheet` | 22,378 | `391f66616ad823d4372244a2552171e97cdd6da3cf4e238a8e9f3ccb4cf0e81d` |
| `proteomics_dia_PXD055981` | `human_canonical_uniprotkb_proteome_UP000005640_2023_12_16.fasta` | `fasta_human` | 39,640,337 | `826a6ac22f37375bef8d41de13e9771fbb49d1dfecca8445709d888f54451612` |
| `proteomics_dia_PXD055981` | `yeast_canonical_uniprotkb_proteome_UP000002311_2023_12_16.fasta` | `fasta_yeast` | 3,853,617 | `a0bd5fc876510a3b8e6439d8c213b1720044e805e2beb484bb983e52ef4d9ba4` |
| `proteomics_dia_PXD055981` | `Ecoli_canonical_uniprotkb_proteome_UP000000625_2023_12_16.fasta` | `fasta_ecoli` | 1,890,883 | `5c753e3f2f530e77264f3694712b7a917dd8d4a30d6ea20ecd966507212dda74` |

`ultra-lfq-libgen.log.txt` (53,639 bytes, MANIFEST `5d6917adb7aabdaee26284f168698d80aa29ada02adc23ccccec07fec91a7226`) is in the manifest for this ticket as a supporting file and is not an input of the stage. The UniProt annotation cache of the ticket (4.1) does not exist yet: it is built by the ticket's record phase R0 and has no hash here.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.05 log2 for P1, G-FF and the frame; 0.05 in slope; 0.02 for statement B), levels (98.75 %, 99.17 %), guards, baselines, coverage condition or decision rule, and forms no run-level interval for this ticket. It reports no statement A, B or C and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|
| 2026-12-02 (VAL-543): `prepare.R` `readSheetAmounts` reads the mix label from column J and the four amounts from K to N of the deposited design sheet, and computes the ratio as yeast / E. coli, matching rows to the mixes by label (hyphen to underscore); the frozen reader read five numeric columns | The frozen reader did not match the deposited sheet: the label sits in J and no ratio column exists (found at the first real truth build). The correction reads the same deposited weighed amounts; the five reference ratios printed by the ticket equal yeast / E. coli of those amounts (desk read of the design sheet, no run data). | No: the amounts are design amounts from the deposited sheet, read before and independent of any run data; no run result enters the reader. The truth values are unchanged in meaning. | Both hashes recorded: `prepare.R` sha256 before `837a2cb996a4c0b897aceb9dcf15d355ce2cdd7cdc5158dc2fcc3921f27b8d5f`, after `9bcb765faa6e9fba10942e4001ec5b208df9931e5a0d26f54f3edf7b5bf2e580`. Declared in the stage declaration section 5d. |

## (e) Methods sentence

"Fold-change errors and false discovery proportions of each RUV option on one unit of the deposited PXD055981 DIA-NN report (200 SPD, 15 ng, four mixes) were computed against the weighed mixing truth in a real-data stage that ran before the validation protocol for this data set was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim (KIT-161 limits IonStar to non-inferiority) is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-160 that code is `score-k160.R` and `tests/test-score-k160.R` (ticket 8, 10), and `tests/test-coverage-k160.R` (section 23): none exists at this commit.

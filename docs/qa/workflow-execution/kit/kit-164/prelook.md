# KIT-164 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-164, ticket revision 1.10, snapshot `ticket-snapshot.md` (SHA-256 `1c29a6c0525b3bb5988e5db7248e546a3f1f4c3e5fda8d423aad9f8d6e687a3e`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-297 3.1 and 3.2) runs the options the transcriptomics route offers (legacy Automatic, legacy Manual, `groups_all_features`, `first_pass_nulls`, `none`, and `supplied_controls` only if the count table holds `ERCC-` rows) as its own journey on three sets drawn from the Quartet RNA counts that this ticket also uses (OMIX002254): `quartet_bal` (all 21 batches, donors D5 and D6, 126 libraries, group = donor, nuisance factor batch), `quartet_pairs` (the two-batch cross pairs, 12 pair-contrasts of 3 against 3 libraries, batch aliased with donor) and `quartet_batch` (each of the 21 batches alone, D5 against D6 at 3 against 3, 21 units). It does not build this ticket's designs: no one-donor pseudo-groups, no placement of batches by protocol, no binomial thinning, no planted genes, no families E1, E2, N, R8 or R21, no `oracle` and no `baseline` arm.

On those option runs it computes, per option (KIT-295 6.4, KIT-297 6.4.1 and 6.4.2): the true positive rate and the bias and root mean square error of the log2 fold change against KIT-163's v0.2.4 reference (`DEGtype`, `meanlogFC`), the count of calls outside the reference DEG set (labelled so; **no false discovery proportion**, because the reference has no confirmed nulls, KIT-164 1.3), cross-batch reproducibility of the signed calls, and the k each option chose, its refusals and its calls.

**Overlap with this ticket's verdicts.** The ticket's verdicts (steps 1 to 5, rows 1L and 2L, and the readings REC-1 to REC-5 of 5.12) read the false discovery proportion (FDP-sim), the null rate and the power on planted truth in the exact-truth families E1, E2 and N (5.9, 5.12). The stage computes none of these, and does not run the designs they are scored on. What it shares is the same options, the same package kernels at the same release commit, the same 252 libraries, and quantities of the kind this ticket's secondary reference-scored families R8 and R21 report (sensitivity, bias and root mean square error against the same reference, 5.8; labelled secondary, with no limit, no step and no recommendation reading depending on them). It also records each option's k and refusals, which this ticket reports beside steps 3 and 4 and the descriptive table (legacy's share of designs at its cap of 3 factors, 5.9; refusal shares, 5.3), but on other designs (21 batches or two batches, not six batches of one donor's libraries). The stage's `legacy Automatic`, `groups_all_features`, `first_pass_nulls` and `none` runs are this ticket's `legacy`, `recommended`, `first_pass` and `none` arms in the same option, run through the stage's own runner and not through this ticket's counted run.

What was known of this data before this record: the ticket records no figure computed on the OMIX002254 counts for its own families; its sections 1.1, 1.2 and 5.7 give only simulated figures and arithmetic, and its section 1.3 gives the structure of the Quartet reference (the reference has no confirmed nulls). The ticket's gates G-A to G-D and KIT-163's gates F1 to F3 and F6 have not been run for this ticket (see `frozen-rules.md`, section C of the open choices). No FDP, null rate, power, call count or fold change on these counts had been computed for this ticket before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (the rows whose ticket column includes KIT-164, retrieved 2026-11-23; `OMIX002254-01.csv` has no checksum at its source, only its size can be checked there; the hash below is the manifest's own). Every runner job refuses a file whose SHA-256 differs. Roles are named by the preparer from the file names; the manifest has no role column.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `transcriptomics_quartet` | `OMIX002254-01.csv` | `counts` | 42,722,792 | `1ac780fac4e478a5d5f5681ca0c5f0bc614fc582c1bd2f4611e59a24cda18192` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `ref_data_fc_value.csv` | `reference_fc` | 1,643,556 | `7433b129ba32dc27b4505d778b74f2d72d04588cf692377c8eb3f6efba3c034a` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `ref_data_qc_value.csv` | `reference_qc` | 1,086 | `566d7b3de3e644e73db494ed475ba09f520c417c80cafb446c2d1a387db9b81c` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `config.R` | `program` | 7,787 | `29563827e2571055a7056bb6701045af0d20877aa2c84f32fb5530fbfd57b86b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `multiple_group_output.R` | `program` | 9,989 | `8e0ef0632e5f1da9932d75eddd675ff22145ff9f48480597c99fbb57cbaf65c7` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `one_group_output.R` | `program` | 4,043 | `fe9ba0cd1297a8e4fb8aff309834b2e364b158bdad573123de8fb0e6aa89a8da` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `exp2qcdt.R` | `program` | 2,450 | `5ef985ff862956d0fffbed536e47c08279e2c231a1090646d64f17a76eaea49b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `DESCRIPTION` | `program_metadata` | 605 | `514cc706fbfd52d149b88b7d948bcf58411bd1d842221acb833be287ef5496bf` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.4` | `LICENSE.md` | `licence` | 14,199 | `721c2da257578bace3332b14d8ea06643d7d26753e7ef25a837b4e904edc0bf5` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `ref_data_fc_value.csv` | `reference_fc` | 2,960,249 | `d607913553945636464f39c5f8884c38b527c0da640b257e2b99ef49c76edf2b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `ref_data_qc_value.csv` | `reference_qc` | 1,138 | `5bed470cf0318727f026343d8610462cc653dc9f5931b9e3e16fb0e133468859` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `config.R` | `program` | 7,787 | `29563827e2571055a7056bb6701045af0d20877aa2c84f32fb5530fbfd57b86b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `multiple_group_output.R` | `program` | 9,832 | `27bc8609c30ad3db2abc76d2665fa9c098b2ea6a453028e1ed94c7ab194c84d3` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `one_group_output.R` | `program` | 4,043 | `fe9ba0cd1297a8e4fb8aff309834b2e364b158bdad573123de8fb0e6aa89a8da` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `exp2qcdt.R` | `program` | 2,450 | `5ef985ff862956d0fffbed536e47c08279e2c231a1090646d64f17a76eaea49b` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `DESCRIPTION` | `program_metadata` | 605 | `dd17c4476127aa62ca70cdc2e95890e814dcf9f11d3f51b8226cbdaa76f02c7d` |
| `transcriptomics_quartet/quartet-rseqc-report_v0.2.3` | `LICENSE.md` | `licence` | 14,199 | `721c2da257578bace3332b14d8ea06643d7d26753e7ef25a837b4e904edc0bf5` |

The licence of `OMIX002254-01.csv` is none stated (`redistributable` no): feature-level tables derived from it are not published (ticket section 4; KIT-295 VAL-467 overrides this for figures only). The reference files and scripts are EPL-2.0 (`redistributable` yes). The v0.2.3 files are the pre-revision reference, kept in the manifest and not the bound reference of this ticket (KIT-163's A01: v0.2.4 holds the revised reference). `refdata.R` and `DEG_limma.R` at commit 8ea310cd (ticket section 4) are not rows of this manifest selection for KIT-164. The ticket's own design tables, `designs-k164.R` and the other code files do not exist yet and have no hash here; the data preparation is KIT-163's `prepare.R`, pinned in KIT-163's freeze.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (0.075 and 0.015 limits, the non-inferiority margin 0.025, the superiority margin 0.05, step 5's 0.02), levels (the one-sided 97.5 % bound, the Bonferroni level of 5.12), guards (the power guard of 0.20, step 5's label), sequence, precedence, comparability rule or precision floor, forms no delete-one-batch interval for this ticket, and runs none of its gates. It reports no step, no reading of 5.10 or 5.12, and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"True positive rates and fold-change errors of each transcriptomics RUV option on the deposited Quartet RNA-seq counts (OMIX002254; 21 batches; donors D5 and D6 and the cross-batch pairs) were computed against the Quartet reference in a real-data stage that ran before the validation protocol for the exact-truth designs built from the same counts was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-164 that code is `scoring-k164.R` and its tests under `tests/` (ticket 7.1, 9), `tests/coverage-k164.R` (G-D, section 3), `designs-k164.R` and `kernel-arms-k164.R`: none exists at this commit.

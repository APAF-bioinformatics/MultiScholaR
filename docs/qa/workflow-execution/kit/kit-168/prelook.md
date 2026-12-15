# KIT-168 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-168, ticket revision 1.10, snapshot `ticket-snapshot.md` (SHA-256 `1ed26fce72b4676d311dbd08d032e409550a6493bd3068b8a3523809cbeb888b`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-297 3.1) runs every RUV option of the transcriptomics route (legacy Automatic, legacy Manual, `groups_all_features`, `first_pass_nulls`, `none`; supplied controls do not apply, the gene-level object holds no spike-in rows) as its own journey on one unit of this ticket's data: the Bioconductor `airway` 1.32.0 object (eight samples: four cell lines, each untreated and dexamethasone; group = treatment, contrast dexamethasone minus untreated; nuisance factor the cell line). It runs no simulation, no gene-set test, no enrichment and no scenario of this ticket.

On those option runs it computes, per option (KIT-295 6.2 to 6.4): the PCA separation of the groups (within-group spread, between-group distance and their ratio) beside the matched baseline, the companions (silhouette, median partial R-squared of the cell line beside the group, agreement between options), the counts of features tested and of up and down calls at the app's own rule, the k and rule of each option, the residual-variation (RLE) and p-value histogram with its pi0 estimate. Truth accuracy is not applicable (airway has no reference) and LISI is not computed (n = 8). The stage keeps each option's differential-expression table.

**This includes quantities this ticket's verdicts judge.** The ticket's verdicts V1, V5 and V6a read the airway shipped arm's DE lists (the up list, GO:BP, the declared term GO:0051384 and the six declared genes FKBP5, TSC22D3, PER1, KLF15, ZBTB16 and DUSP1 called up). The stage's `auto` option is the shipped arm (legacy Automatic) on the same counts, run through the stage's own runner and not through this ticket's counted run, and the stage's DE table and its counts of up and down calls are those lists. The stage computes no gene-set statistic, so it does not compute V1, V5 or V6a, but anyone reading its DE table can see which of the six genes were called and how many genes each list holds, which fixes whether the ticket's outcomes "fewer than 5 or more than 500 genes in B" and "found" can arise. The stage's other options bear on the ticket's three descriptive RUV arms.

What was known of this data set before this record: the ticket records no count, DE list, rank or p-value for airway. It records an assumed order of magnitude for the filtered count quantiles (25, 400 and 4,000, "assumed", 6.4) and an inference, not a measurement, that at airway depth almost every DE gene above 50 counts is called (6.4); the share of GO:0051384's human annotations that are electronic (79 percent, V5); and that no annotation of that term cites the airway paper (V5). Gate F4 (the tarball's loading, the count quantiles, the dispersion trend) has not run. The airway paper's own result, that dexamethasone induces known glucocorticoid-response genes, is external biology the ticket fixes before reading the data (6.5). No fold change, DE count or enrichment on this object had been computed for this ticket before this record.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-168, retrieved 2026-11-23) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `transcriptomics_airway` | `airway_1.32.0.tar.gz` (Bioconductor 3.23; MD5 `62e7f3d13529d4829c77f8f949beb018` per the manifest, which matched) | `airway_data` | 24,756,071 | `829f654fc8075ac9d810574e8a8d4672e69e847c45fa2ce598d1ffbc30c7fe19` |

The member the preparation reads is `airway/data/airway.RData` (5,651,312 bytes by the tar header; the ticket writes `airway.rda`, see `frozen-rules.md` section D, item 1). The member's own SHA-256 is computed by the record phase and is not in this record.

`gprofiler_full_hsapiens.ENSG.gmt` (100,822,473 bytes, MANIFEST `58a3d835d269bf2603b6777525c22c3773e5b5cde0da6073ab8927014a3aee3e`; g:Profiler published no checksum) is in the manifest for this ticket and is not an input of the stage: the stage runs no gene-set test. The UniProt human GO table and the GO:BP capture of the ticket (4, F2) do not exist yet and have no hash here.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, margins (1e-6 for V1 and V2, 0.075 for V3 and V6a, 0.15 for F5, BH 0.05 for V5), set-size limits (5 to 500), pre-selection or decision rules, and forms no interval for this ticket. It reports no V1, V5 or V6a result and says that no method passes or fails (KIT-295 12 criterion 6). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"Differential-expression tables of each RUV option on the Bioconductor airway data (eight samples, dexamethasone against untreated, four cell lines) were computed in a real-data stage that ran before the validation protocol for gene-set tests was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-168 that code is `score-k168.R` with `tests/test-score-k168.R`, `checks.R`, `simulate.R`, `capture-golden.R` and `gate-off-identity.R` (ticket 10, 12): none exists at this commit. `prepare.R` and `inputs.tsv` do exist and are pinned by SHA-256 in the freeze (KIT-295 7.0 item 3).

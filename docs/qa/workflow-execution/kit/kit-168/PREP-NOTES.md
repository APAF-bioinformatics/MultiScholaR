# KIT-168 preparation notes (for the KIT-295 and KIT-297 ticket-side runner)

Nothing here was run: there is no R on the writing machine. `prepare.R`, `tests/test-prepare.R` and `inputs.tsv` were written blind against the harness at `docs/qa/workflow-execution/kit/kit-159/harness`, and the first job that sources them is also their first test (ticket tests, failing first, on a runner). The airway tarball was not extracted; only its tar header (member names and sizes) and `MANIFEST.tsv` were read.

## Files

| File | What it is |
|---|---|
| `inputs.tsv` | The one input of ticket 4 in the harness schema: the tarball (URL, bytes, SHA-256 as in `MANIFEST.tsv`), `data`, `permitted`, `commit = FALSE`, member `airway/data/airway.RData` through `members-airway_data.tsv`. |
| `prepare.R` | `prepareInputs`, `buildTruth`, `featureKey` (the harness contract) and `workflowCall` (for the runner). |
| `tests/test-prepare.R` | testthat file with synthetic fixtures only (a synthetic `RangedSummarizedExperiment` saved as `airway.RData`; a tarball built in a temporary folder). |
| `frozen-rules.md`, `build_frozen_rules.py`, `prelook.md` | The freeze record (KIT-295 7.0). |

R packages used: cli, checkmate (hard in the lockfile); SummarizedExperiment 1.42.0, GenomicRanges 1.64.0, IRanges 2.46.0, BiocGenerics 0.58.1 (all four in `packaging/multischolar.lock.json`, Bioconductor 3.23, as `suggests-only` entries, so the runner's library must be the lockfile library with suggests installed; no shortfall in the lockfile). Tests also use withr, testthat, S4Vectors (lockfile) and, where installed, msrval. `utils::untar` and `load` read the tarball and the `.RData`.

## Two things that differ from the ticket's text

1. **The member is `airway/data/airway.RData`, not `airway/data/airway.rda`** (ticket line 123, KIT-295 4.5). The tar header of the 24,756,071-byte tarball lists `airway/data/airway.RData` (5,651,312 bytes) and `airway/data/gse.rda` (6,197,323 bytes). `airway.rda` does not exist. `inputs.tsv` and `prepare.R` use `airway.RData`; the snapshot is not edited.
2. **`members-airway_data.tsv` is not written.** It needs the member's SHA-256, which the record phase computes (`valRecordInputs`, hash and size only); I did not open the tarball's content. Until the record phase writes it, `valFetchInputs` refuses `inputs.tsv` (members file missing). The licence text in `inputs.tsv` is `MANIFEST.tsv`'s ("LGPL (package DESCRIPTION)"); the ticket asks for the verbatim `DESCRIPTION` text at the record phase. The citation is the ticket's wording with the DOI unconfirmed (ticket 4 stop rule). The archive URL KIT-295 3.2 item 4 asks to pin as well is not in `MANIFEST.tsv` and is not invented here.

## How the runner calls it

1. `source` it into an isolated environment (`msrval::valTicketEnv("prepare.R")` does it; it skips `tests/`).
2. `prep <- env$prepareInputs(data_dir, work_dir)`. One data set, one unit: `prep$units[["airway-full"]]`. The call prints nothing.
3. The unit carries what the harness reads (names as in `phases.R`): `files$counts` (`counts.tsv`), `files$lengths` (`gene-lengths.tsv`), `design` (`sample`, `group`, `replicate`, `cell`), `design_path`, `contrasts` (`dex-untrt`), `contrast_pairs` (`list(c("dex", "untrt"))`), `import_tool = "trx_counts"`, `import_values = list()`, `assays = NULL`, `nuisance = "cell"`, `length_source`.
4. For `valRunWorkflow` use `env$workflowCall(unit)`: route `trx_screen`, `script_args` for `valActionScript()`, `files` (`counts` only), `design` (`sample`, `group`), `forced_inputs` empty (the ticket declares none for this route). The arm, the seed, `technical_replicates = FALSE` and the RUV option are the runner's. KIT-297 3.1 gives the nuisance factor (the cell line) and the five options; this file only provides the cell line as a design column.
5. `buildTruth(data_dir)` returns two tables, `declared_genes` (six rows: FKBP5, TSC22D3, PER1, KLF15, ZBTB16, DUSP1, found by symbol in the object's `rowData`, expected up) and `declared_term` (`GO:0051384`, expected up). `expected` is the direction (+1), not a fold change. KIT-297 6.4.1 says truth accuracy is not applicable to airway (no reference), so the stage does not score them; they are for the ticket's own verdicts (V5).
6. `featureKey(feature_id, arm)` is the Ensembl id with a trailing `.<digits>` removed, `ok`; empty or NA is `unmapped`; it ignores the arm.

## Units and files written (under `work_dir`)

`airway/airway-full/counts.tsv` (`GeneID`, `GeneName`, both the Ensembl gene id, then one integer column per sample named by the SRA run accession; every gene of the object, no filter; not a `Length` column, because the transcriptomics import treats every column that is not the id or the name as a sample); `gene-lengths.tsv` (`GeneID`, `length`, `length_source = airway_rowRanges_union_exon`: `sum(width(reduce(rowRanges)))`, the bases in the union of each gene's exons); `design.tsv`; `contrasts.tsv`; and `prepare-counts.tsv` beside the data-set folder. A runner that wants the `Length`-column import form (ticket 4, "count-table `Length` column when declared at import") builds it from the two tables; none is written here because it would change the sample columns.

## Counts the preparation records

`prepare-counts.tsv` holds `samples`, `cell_lines`, `samples_dex`, `samples_untrt`, `genes`, `genes_all_zero`, `genes_with_length` and `declared_genes_found`. KIT-297 3.1 says "the eight columns confirmed by counting at preparation": `designFromColData` refuses anything other than eight samples, four cell lines, one dexamethasone and one untreated sample each, and `colData$dex` holding exactly `trt` and `untrt`. No count is stated in the ticket or here as fact; the values are read at the first run.

## Assumptions that cannot be checked without the data

Each refuses loudly rather than continuing.

1. **The object `airway`** is a `RangedSummarizedExperiment` in `airway.RData`, with the assay `counts`, `colData` columns `Run`, `cell` and `dex`, count columns named by `Run`, and `rowRanges` a `GRangesList` of exons per gene named by Ensembl id (the package's documented layout, not read here). A missing piece refuses (`val_spec_invalid`).
2. **The symbols.** `rowData` carries `symbol` or `gene_name` (the first present is used), and each of the six declared symbols appears exactly once; otherwise `buildTruth` refuses (`val_truth_invalid`). I did not hard-code the six Ensembl ids; the ticket does not give them.
3. **`dex` values** `trt` and `untrt`; they become the groups `dex` and `untrt`.
4. **Sample names.** The count columns keep the run accessions. Whether the transcriptomics import's design step matches them as they are is handled by the harness's own `e2e_match_available_values` (as it does for the other omics); not run.
5. **Truth keys.** The harness's `valCheckTruth` needs `key`, `class`, `expected`, `truth_status` unique per key; the term table's key `GO:0051384` is not a feature of the universe. Whether the harness or the ticket's scoring code accepts a truth key outside the universe is not checked.
6. **`IRanges::reduce`, `BiocGenerics::width` and `sum` on the resulting `IntegerList`** are used as in the standard gene-length idiom; not run.
7. **Gene length over exons of both strands.** `reduce` is stranded; an Ensembl gene's exons share one strand, so the union per gene is unaffected.

## Choices the ticket leaves open (also in the last section of `frozen-rules.md`)

Tarball member spelling (above); the group labels `dex` and `untrt` and the contrast `dex-untrt`; run accessions as sample names; the length in its own table; the truth's two tables and their direction coding; symbols read from `rowData`; `featureKey` as stated; ids `airway` and `airway-full`; replicate = rank within the group in the object's column order; no seed set here; the member's hash and the licence text left to the record phase.

## Not done here

`score-k168.R`, `checks.R`, `simulate.R`, `capture-golden.R`, `gate-off-identity.R`, the V1 to V10 checks, the gates F1 to F6, the declarations, the GMT or GO table: outside this work item. No R was run, so the tests have not been shown to fail before `prepare.R` exists or to pass after it; the first request that runs `val-tests.R --ticket` does both.

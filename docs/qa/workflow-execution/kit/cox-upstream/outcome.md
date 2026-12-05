# cox-upstream: outcome

Declared post hoc diagnostic after VAL-655; replaces no KIT-296 number. Package code = counted commit 1e223c96b plus harness-only commits on branch `cox-upstream` (8e5e14266). Run 47569466286 (request `cox-upstream-a1`), one send, 1.15 of 4 core-h. Aggregates only.

## Result (cox-full, RUV none, H − L; log2(H/L) = mean log2 over H minus mean over L)

Scored classes on the keys DA tested (2,122 human, 1,541 E. coli):

| Stage | Human n | Human mean | Human median | Human quartiles | E. coli n | E. coli mean | E. coli median |
|---|---|---|---|---|---|---|---|
| Truth (expected) | | 0 | 0 | | | 1.585 | 1.585 |
| Deposit `LFQ intensity` | 2,122 | **−0.495** | −0.516 | −0.706, −0.303 | 1,541 | **1.245** | 1.218 |
| Deposit `Intensity` (not normalised between runs) | 2,122 | +0.329 | +0.308 | +0.024, +0.569 | 1,541 | 2.290 | 2.255 |
| Deposit `iBAQ` | 2,122 | +0.329 | +0.308 | as Intensity | 1,541 | 2.290 | 2.255 |
| After `importMaxQuantData` | 2,120 | −0.495 | −0.516 | −0.706, −0.303 | 1,541 | 1.245 | 1.218 |
| DA log2FC, normalisation none (N2) | 2,122 | **−0.495** | −0.516 | −0.706, −0.303 | 1,541 | **1.245** | 1.218 |
| DA log2FC, cyclic loess (N1, the shipped default) | 2,122 | −0.476 | −0.507 | −0.719, −0.246 | 1,541 | 1.227 | 1.203 |

Scorer `truth_bias` of the same run: human −0.495 (N2), −0.476 (N1); E. coli −0.340 (N2), −0.358 (N1): VAL-655 reproduced.

Other row sets of the deposit `LFQ intensity`: at least 1 value per group, human −0.489 (n 2,289), E. coli 1.234 (n 1,600); at least 2 per group, human −0.495 (n 2,153), E. coli 1.245 (n 1,541). Rows not scored by the truth ("header missing", n 1,163 among the tested keys): mean −0.464, median −0.493, i.e. they sit with the human class.

Per-sample offsets in the deposit `LFQ intensity` (median of value minus row mean, complete rows): human H1..H3 −0.25, −0.23, −0.30, L1..L3 +0.25, +0.30, +0.24; E. coli H +0.62, +0.64, +0.61, L −0.62, −0.58, −0.64. Every replicate carries the offset; no single run causes it. In `Intensity` the human offsets scatter from −0.49 to +0.53 (un-normalised loading).

## Reading against the predictions (predictions.md, committed before the send)

- (a) the deposited values: **met**. Deposit mean −0.495 (predicted −0.55 to −0.44), median −0.516; after import equal; DA with normalisation off equal in n, mean, median and both quartiles to three decimals.
- (b) the import: refuted (deposit not near 0; reader output equals the deposit).
- (c) the filters: refuted (the deposit is at −0.49 on every row set, before any filter; no selection effect: −0.489 on all rows against −0.495 on the tested keys).
- (e) the DA step: refuted (DA equals the deposit's group-mean difference class for class).
- (d) the truth frame: direction right (E. coli positive at every stage, so H is the 30 µg mix); expected values 1.585 and 0 as the ticket declares; species assignment clean (human quartiles −0.71 and −0.30, no upper tail). The frame of the deposit is neither the truth's human-constant frame (0, 1.585) nor exactly the equal-total-load frame (−0.363, 1.222): observed −0.495 and 1.245, a gap of 1.74.
- Descriptive: `Intensity` puts the human class at +0.33 and `LFQ intensity` at −0.50. MaxLFQ's own between-run normalisation moved the human class by about −0.83 relative to the summed intensities. The offset in the LFQ values is a product of that normalisation, as the paper says of its own figure ("the non-changing population was centered not exactly at zero but at slightly negative values").

## Not obtained

The aggregates of the intermediate states (after each filter, `matrix_pre_ruv`, `matrix`) and the per-feature check of DA against the matrix: the state matrices' sample columns are not named H1..L3 and one state of the history was not written, so those stages carry `error` rows (instrument, no result). Not re-sent: the two ends of the chain (deposit, DA with normalisation off) agree to three decimals in every statistic, so nothing between them moves the class; the correction pass was left unused.

## Verdict

The offset is in the deposited MaxLFQ values (candidate (a)), produced by MaxQuant's delayed normalisation on a sample pair in which about a third of the proteins move one way. The package's import, filters and DA pass it through unchanged; the default cyclic loess changes it by +0.02. Not a package defect.
